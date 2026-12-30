#include "network.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <fstream>
#include <iterator>
#include <optional>
#include <regex>
#include <sstream>
#include <stdexcept>
#include <unordered_set>

namespace ccr {
namespace {

std::string trim(std::string_view value) {
    const auto begin = value.find_first_not_of(" \t\r\n");
    if (begin == std::string_view::npos) return {};
    return std::string(value.substr(begin, value.find_last_not_of(" \t\r\n") - begin + 1));
}

std::string upper(std::string value) {
    std::transform(value.begin(), value.end(), value.begin(), [](unsigned char c) {
        return static_cast<char>(std::toupper(c));
    });
    return value;
}

std::string command_key(std::string_view value) {
    std::string key;
    for (const unsigned char c : value) {
        if (!std::isspace(c)) key.push_back(static_cast<char>(std::toupper(c)));
    }
    return key;
}

[[noreturn]] void fail(std::size_t line, const std::string& message) {
    throw std::runtime_error("Mechanism line " + std::to_string(line) + ": " + message);
}

bool identifier(const std::string& value) {
    return !value.empty() && std::all_of(value.begin(), value.end(), [](unsigned char c) {
        return std::isalnum(c) || c == '_';
    });
}

using SpeciesSet = std::unordered_set<std::string>;

void require_species(const std::string& species, const SpeciesSet& known, std::size_t line) {
    if (!identifier(species) || !known.count(species)) {
        fail(line, "unknown or invalid species '" + species + "'");
    }
}

std::vector<Term> parse_terms(const std::string& expression, const SpeciesSet& known,
                              std::size_t line) {
    static const std::regex term_pattern(
        R"(\s*(?:((?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eEdD][+-]?[0-9]+)?)\s*\*\s*)?([A-Za-z0-9_]+)\s*)");
    const std::string text = trim(expression);
    if (text.empty()) fail(line, "empty reaction side or product group");
    std::vector<Term> terms;
    auto cursor = text.cbegin();
    while (cursor != text.cend()) {
        std::match_results<std::string::const_iterator> match;
        if (!std::regex_search(cursor, text.cend(), match, term_pattern,
                               std::regex_constants::match_continuous)) {
            fail(line, "invalid stoichiometric term near '" + std::string(cursor, text.cend()) + "'");
        }
        double coefficient = 1.0;
        if (match[1].matched) {
            std::string number = match[1].str();
            std::replace(number.begin(), number.end(), 'D', 'E');
            std::replace(number.begin(), number.end(), 'd', 'e');
            try {
                coefficient = std::stod(number);
            } catch (const std::exception&) {
                fail(line, "invalid stoichiometric coefficient '" + number + "'");
            }
        }
        if (!(coefficient > 0.0) || !std::isfinite(coefficient)) {
            fail(line, "stoichiometric coefficients must be finite and positive");
        }
        const std::string species = upper(match[2].str());
        require_species(species, known, line);
        const auto existing = std::find_if(terms.begin(), terms.end(), [&](const Term& t) {
            return t.species == species;
        });
        if (existing == terms.end()) {
            terms.push_back({species, coefficient});
        } else {
            existing->coefficient += coefficient;
            if (!std::isfinite(existing->coefficient)) fail(line, "coefficient sum overflow");
        }
        cursor += match.length();
        if (cursor == text.cend()) break;
        if (*cursor != '+') fail(line, "expected '+' between stoichiometric terms");
        ++cursor;
        if (trim(std::string(cursor, text.cend())).empty()) {
            fail(line, "trailing '+' in reaction side");
        }
    }
    return terms;
}

std::vector<std::vector<Term>> parse_groups(const std::string& expression,
                                           const SpeciesSet& known, std::size_t line) {
    std::vector<std::vector<Term>> groups;
    const std::string text = trim(expression);
    std::size_t cursor = 0;
    while (cursor < text.size()) {
        while (cursor < text.size() && std::isspace(static_cast<unsigned char>(text[cursor]))) ++cursor;
        if (cursor == text.size() || text[cursor] != '(') {
            fail(line, "EXTGRP products must be comma-separated parenthesized alternatives");
        }
        const std::size_t start = ++cursor;
        while (cursor < text.size() && text[cursor] != ')') {
            if (text[cursor] == '(') fail(line, "nested product-group parentheses are unsupported");
            ++cursor;
        }
        if (cursor == text.size()) fail(line, "unclosed product-group parenthesis");
        groups.push_back(parse_terms(text.substr(start, cursor - start), known, line));
        ++cursor;
        while (cursor < text.size() && std::isspace(static_cast<unsigned char>(text[cursor]))) ++cursor;
        if (cursor == text.size()) break;
        if (text[cursor] != ',') fail(line, "expected ',' between product groups");
        ++cursor;
        if (trim(std::string_view(text).substr(cursor)).empty()) fail(line, "trailing product-group comma");
    }
    if (groups.empty()) fail(line, "no product alternatives in EXTGRP reaction");
    return groups;
}

std::vector<std::string> parse_species_set(const std::string& expression,
                                          const SpeciesSet& known, std::size_t line) {
    std::vector<std::string> species;
    std::size_t cursor = 0;
    while (true) {
        const auto end = expression.find(',', cursor);
        const auto token = upper(trim(std::string_view(expression).substr(
            cursor, end == std::string::npos ? end : end - cursor)));
        require_species(token, known, line);
        if (std::find(species.begin(), species.end(), token) != species.end()) {
            fail(line, "duplicate member in EXT1 species set: " + token);
        }
        species.push_back(token);
        if (end == std::string::npos) break;
        cursor = end + 1;
    }
    return species;
}

Reaction parse_reaction(const std::string& text, std::size_t line, std::size_t index,
                        const SpeciesSet& known) {
    Reaction reaction;
    reaction.index = index;
    reaction.source_line = line;
    const auto first_colon = text.find(':');
    if (first_colon == std::string::npos) fail(line, "missing reaction name separator");
    reaction.name = trim(std::string_view(text).substr(0, first_colon));
    if (!identifier(reaction.name)) fail(line, "invalid reaction name");
    const auto tags_start = text.find(':', first_colon + 1);
    if (tags_start == std::string::npos) fail(line, "missing USER kinetic class");
    reaction.source_equation = trim(std::string_view(text).substr(first_colon + 1,
                                                                   tags_start - first_colon - 1));
    bool has_user = false;
    bool has_extension = false;
    std::size_t cursor = tags_start + 1;
    while (true) {
        const auto end = text.find(':', cursor);
        const std::string tag = command_key(std::string_view(text).substr(
            cursor, end == std::string::npos ? end : end - cursor));
        if (tag.rfind("USER", 0) == 0 && tag.size() > 4 &&
            std::all_of(tag.begin() + 4, tag.end(), [](unsigned char c) { return std::isdigit(c); })) {
            if (has_user) fail(line, "duplicate USER kinetic class");
            try {
                reaction.user_class = std::stoi(tag.substr(4));
            } catch (const std::exception&) {
                fail(line, "invalid USER kinetic class");
            }
            if (reaction.user_class <= 0) fail(line, "USER kinetic class must be positive");
            has_user = true;
        } else if (tag == "EXTGRP" || tag == "EXT1") {
            if (has_extension) fail(line, "multiple reaction extension tags");
            reaction.kind = tag == "EXTGRP" ? ReactionKind::product_groups : ReactionKind::extended_species_set;
            has_extension = true;
        } else {
            fail(line, "unknown reaction tag '" + tag + "'");
        }
        if (end == std::string::npos) break;
        cursor = end + 1;
    }
    if (!has_user) fail(line, "missing USER kinetic class");
    const auto reversible = reaction.source_equation.find("<=>");
    const auto arrow = reversible != std::string::npos ? reversible : reaction.source_equation.find("=>");
    if (arrow == std::string::npos) fail(line, "missing reaction arrow");
    reaction.reversible = reversible != std::string::npos;
    const auto width = reaction.reversible ? 3U : 2U;
    const std::string lhs = trim(std::string_view(reaction.source_equation).substr(0, arrow));
    const std::string rhs = trim(std::string_view(reaction.source_equation).substr(arrow + width));
    if (lhs.find_first_of("<=>") != std::string::npos || rhs.find_first_of("<=>") != std::string::npos) {
        fail(line, "multiple or malformed reaction arrows");
    }
    if (reaction.kind == ReactionKind::extended_species_set) {
        reaction.extended_reactants = parse_species_set(lhs, known, line);
        reaction.extended_products = parse_species_set(rhs, known, line);
    } else {
        reaction.reactants = parse_terms(lhs, known, line);
        if (reaction.kind == ReactionKind::product_groups) {
            reaction.product_groups = parse_groups(rhs, known, line);
        } else {
            reaction.product_groups.push_back(parse_terms(rhs, known, line));
        }
    }
    return reaction;
}

struct Atoms { double carbon; double hydrogen; };

std::optional<Atoms> lump_atoms(const std::string& name) {
    if (name == "H2") return Atoms{0, 2};
    static const std::regex pattern(R"(^(MBP|SBP|NP|IP|5N|6N|P|N|A)([0-9]+)$)");
    std::smatch match;
    if (!std::regex_match(name, match, pattern)) return std::nullopt;
    double carbon = 0;
    try {
        carbon = std::stod(match[2].str());
    } catch (const std::exception&) {
        return std::nullopt;
    }
    const std::string family = match[1].str();
    if (!(carbon > 0) || !std::isfinite(carbon)) return std::nullopt;
    if (family == "A") {
        if (carbon < 6) return std::nullopt;
        return Atoms{carbon, 2 * carbon - 6};
    }
    if (family == "5N" || family == "6N" || family == "N") return Atoms{carbon, 2 * carbon};
    return Atoms{carbon, 2 * carbon + 2};
}

}  // namespace

Network parse_mechanism(std::string_view text) {
    Network network;
    SpeciesSet known;
    std::unordered_set<std::string> reaction_names;
    std::istringstream input{std::string(text)};
    std::string raw_line;
    std::size_t line_number = 0;
    bool reading_species = false;
    bool found_species = false;
    bool reading_mechanism = false;
    bool found_mechanism = false;
    bool ended_mechanism = false;
    std::string pending;
    std::size_t pending_line = 0;
    const auto finish_reaction = [&]() {
        if (pending.empty()) return;
        auto reaction = parse_reaction(pending, pending_line, network.reactions.size() + 1, known);
        if (!reaction_names.insert(upper(reaction.name)).second) fail(pending_line, "duplicate reaction name");
        network.reactions.push_back(std::move(reaction));
        pending.clear();
    };
    static const std::regex reaction_start(R"(^[A-Za-z0-9_]+\s*:)");
    while (std::getline(input, raw_line)) {
        ++line_number;
        if (line_number == 1 && raw_line.rfind("\xef\xbb\xbf", 0) == 0) raw_line.erase(0, 3);
        const auto comment = raw_line.find('!');
        const std::string line = trim(std::string_view(raw_line).substr(0, comment));
        if (line.empty()) continue;
        const auto equals = line.find('=');
        const std::string key = equals == std::string::npos ? std::string() : command_key(std::string_view(line).substr(0, equals));
        const std::string assigned = equals == std::string::npos ? std::string() : trim(std::string_view(line).substr(equals + 1));
        if (key == "REACTIONMECHANISM") {
            reading_species = false;
            const auto state = upper(assigned);
            if (state == "START") {
                if (found_mechanism) fail(line_number, "multiple mechanism sections");
                if (network.species.empty()) fail(line_number, "mechanism precedes species declaration");
                found_mechanism = true;
                reading_mechanism = true;
            } else if (state == "END") {
                if (!reading_mechanism) fail(line_number, "mechanism end without start");
                finish_reaction();
                reading_mechanism = false;
                ended_mechanism = true;
            } else {
                fail(line_number, "invalid mechanism section state");
            }
            continue;
        }
        if (reading_mechanism) {
            if (std::regex_search(line, reaction_start)) {
                finish_reaction();
                pending = line;
                pending_line = line_number;
            } else {
                if (pending.empty()) fail(line_number, "reaction continuation without a reaction");
                pending += " " + line;
            }
            continue;
        }
        if (key == "REACTIONDRIVINGFORCEUNIT") network.driving_force_unit = assigned;
        if (key == "RATECONSTANTTIMESCALE") network.rate_constant_time_scale = assigned;
        std::string component_line;
        if (key == "REACTORCOMPONENTS") {
            if (found_species) fail(line_number, "multiple species declarations");
            found_species = true;
            reading_species = true;
            component_line = assigned;
        } else if (reading_species && equals == std::string::npos) {
            component_line = line;
        } else {
            if (equals != std::string::npos) reading_species = false;
            continue;
        }
        if (component_line.empty()) continue;
        std::size_t cursor = 0;
        while (cursor < component_line.size()) {
            const auto comma = component_line.find(',', cursor);
            const auto species = upper(trim(std::string_view(component_line).substr(
                cursor, comma == std::string::npos ? comma : comma - cursor)));
            if (!identifier(species)) fail(line_number, "invalid species declaration");
            if (!known.insert(species).second) fail(line_number, "duplicate species declaration: " + species);
            network.species.push_back(species);
            if (comma == std::string::npos) break;
            cursor = comma + 1;
        }
    }
    if (!found_species || network.species.empty()) fail(line_number, "no reactor species declared");
    if (!found_mechanism || !ended_mechanism || reading_mechanism) fail(line_number, "incomplete reaction mechanism section");
    if (network.reactions.empty()) fail(line_number, "no reactions declared");
    return network;
}

Network load_mechanism(const std::filesystem::path& path) {
    std::ifstream input(path, std::ios::binary);
    if (!input) throw std::runtime_error("Cannot open mechanism: " + path.string());
    const std::string text((std::istreambuf_iterator<char>(input)), std::istreambuf_iterator<char>());
    if (input.bad()) throw std::runtime_error("Cannot read mechanism: " + path.string());
    return parse_mechanism(text);
}

std::vector<ElementBalance> audit_elements(const Network& network) {
    std::vector<ElementBalance> results;
    for (const auto& reaction : network.reactions) {
        if (reaction.kind == ReactionKind::extended_species_set) {
            results.push_back({reaction.index, 0, 0, 0, false,
                               "EXT1 species sets require source coefficient rules and a defined COKE formula"});
            continue;
        }
        for (std::size_t group = 0; group < reaction.product_groups.size(); ++group) {
            ElementBalance result{reaction.index, group + 1, 0, 0, true, {}};
            const auto accumulate = [&](const std::vector<Term>& terms, double sign) {
                for (const auto& term : terms) {
                    const auto atoms = lump_atoms(term.species);
                    if (!atoms) {
                        result.evaluable = false;
                        result.note = "No verified elemental formula for " + term.species;
                        continue;
                    }
                    result.carbon_residual += sign * term.coefficient * atoms->carbon;
                    result.hydrogen_residual += sign * term.coefficient * atoms->hydrogen;
                }
            };
            accumulate(reaction.reactants, -1);
            accumulate(reaction.product_groups[group], 1);
            if (!result.evaluable) {
                result.carbon_residual = 0;
                result.hydrogen_residual = 0;
            } else {
                result.note = "C/H audit under the declared paraffin, monocyclic naphthene and monoaromatic lump formulas";
            }
            results.push_back(std::move(result));
        }
    }
    return results;
}

std::string reaction_kind_name(ReactionKind kind) {
    switch (kind) {
        case ReactionKind::simple: return "simple";
        case ReactionKind::product_groups: return "product_groups";
        case ReactionKind::extended_species_set: return "extended_species_set";
    }
    throw std::invalid_argument("Unknown reaction kind");
}

}  // namespace ccr

#include "io/network.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {

void require(bool condition, const std::string& message) {
    if (!condition) throw std::runtime_error(message);
}

std::string fixture(const std::string& reaction_text) {
    return "Model type = Kinetic\n"
           "Reactor components = H2, P1, P2, P3, P4, P5, MBP6, SBP6, NP6, 5N6, A6, 6N6, COKE\n"
           "Microscopic Reversibility = Yes\n"
           "Reaction Driving Force Unit = Pa\n"
           "Rate Constant Time Scale = H\n"
           "Reaction Mechanism = start\n" + reaction_text +
           "\nReaction Mechanism = end\n";
}

void require_rejected(const std::string& text, const std::string& label) {
    bool rejected = false;
    try {
        (void)ccr::parse_mechanism(text);
    } catch (const std::runtime_error&) {
        rejected = true;
    }
    require(rejected, "Malformed mechanism accepted: " + label);
}

void synthetic_checks() {
    auto network = ccr::parse_mechanism(fixture(
        "! A comment with fake: P1 => P2 :USER1\n"
        "Good: 6n6 <=> a6 + 3*H2 :USER4 ! inline comment\n"
        "BadCarbon: P1 => P2 :USER1\n"
        "BadHydrogen: NP6 => 5N6 :USER2\n"
        "Coking: NP6, MBP6 => COKE,H2 :EXT1 :USER8\n"
        "Channels: NP6 + H2 => (P5 + P1),\n"
        "                       (P3 + P3) :USER5 :EXTGRP"));
    require(network.reactions.size() == 5, "Comment or multiline parsing failed");
    require(network.reactions.front().reactants.front().species == "6N6", "Species case is not canonical");
    require(network.reactions.front().source_line == 8, "Source line number was not preserved");
    require(network.reactions.front().name == "Good", "Reaction name case was not preserved");
    require(network.reactions.front().product_groups[0][1].coefficient == 3, "Coefficient parsing failed");
    const auto& repeated = network.reactions.back().product_groups[1];
    require(repeated.size() == 1 && repeated[0].species == "P3" && repeated[0].coefficient == 2,
            "Repeated products were not accumulated inside their group");
    const auto audit = ccr::audit_elements(network);
    require(audit.size() == 6, "Product alternatives should each have their own audit row");
    require(audit[0].evaluable && std::abs(audit[0].carbon_residual) < 1e-12 &&
            std::abs(audit[0].hydrogen_residual) < 1e-12, "Balanced dehydrogenation failed");
    require(audit[1].evaluable && audit[1].carbon_residual == 1 && audit[1].hydrogen_residual == 2,
            "Carbon imbalance was not detected");
    require(audit[2].evaluable && audit[2].carbon_residual == 0 && audit[2].hydrogen_residual == -2,
            "Hydrogen imbalance was not detected");
    require(!audit[3].evaluable && audit[3].product_group == 0,
            "EXT1 must remain unresolved instead of being reported balanced");
    require(audit[4].evaluable && audit[5].evaluable &&
            audit[4].carbon_residual == 0 && audit[5].carbon_residual == 0 &&
            audit[4].hydrogen_residual == 0 && audit[5].hydrogen_residual == 0,
            "Alternative channels were incorrectly combined");

    const auto fractional = ccr::parse_mechanism(fixture("Fractional: P1 => .5*P2 :USER1"));
    require(fractional.reactions[0].product_groups[0][0].coefficient == 0.5,
            "Fractional stoichiometric coefficient failed");
    const auto exponent = ccr::parse_mechanism(fixture("Exponent: 1D+0*P1 => 1e0*P1 :USER1"));
    require(exponent.reactions[0].reactants[0].coefficient == 1.0, "Fortran coefficient exponent failed");

    require_rejected(fixture("Unknown: P1 => X9 :USER1"), "undeclared species");
    require_rejected(fixture("Broken: P5 + H2 => (P4 + P1, (P3 + P2) :USER6 :EXTGRP"), "nested or unclosed parenthesis");
    require_rejected(fixture("Broken: P5 + H2 => (P4 + P1), :USER6 :EXTGRP"), "trailing group comma");
    require_rejected(fixture("Broken: P1 + => P2 :USER1"), "trailing plus");
    require_rejected(fixture("Broken: 0*P1 => P2 :USER1"), "zero coefficient");
    require_rejected(fixture("Duplicate: P1 => P2 :USER1\nduplicate: P2 => P1 :USER1"), "duplicate reaction name");
    require_rejected(fixture("Broken: P1 => P2 :USER1 :EXT2"), "unknown extension tag");
    require_rejected(fixture("Broken: P1 => P2 :USER1 :USER2"), "duplicate kinetic class");
    require_rejected(fixture("Broken: P1 => P2 => P3 :USER1"), "multiple arrows");
    require_rejected("Reactor components = H2, H2\nReaction Mechanism = start\n"
                     "Broken: H2 => H2 :USER1\nReaction Mechanism = end\n", "duplicate species");
    require_rejected("Reactor components = H2\nReaction Mechanism = start\n"
                     "Broken: H2 => H2 :USER1\n", "missing mechanism end");
}

void source_checks(const std::filesystem::path& path) {
    const auto network = ccr::load_mechanism(path);
    require(network.species.size() == 50, "Source must have 50 species");
    require(network.reactions.size() == 112, "Source must have 112 reactions");
    require(network.driving_force_unit == "Pa", "Wrong source driving-force unit");
    require(network.rate_constant_time_scale == "H", "Wrong source time scale");
    const auto reversible = std::count_if(network.reactions.begin(), network.reactions.end(),
                                          [](const ccr::Reaction& r) { return r.reversible; });
    const auto groups = std::count_if(network.reactions.begin(), network.reactions.end(),
                                      [](const ccr::Reaction& r) { return r.kind == ccr::ReactionKind::product_groups; });
    const auto sets = std::count_if(network.reactions.begin(), network.reactions.end(),
                                    [](const ccr::Reaction& r) { return r.kind == ccr::ReactionKind::extended_species_set; });
    require(reversible == 49, "Source reversible reaction count changed");
    require(groups == 50 && sets == 3, "Source extended reaction classification changed");
    const auto& ring_opening = network.reactions.at(11);
    require(ring_opening.name == "NP62RINGC" && !ring_opening.reversible &&
            ring_opening.reactants.size() == 2 && ring_opening.reactants[0].species == "6N6" &&
            ring_opening.reactants[1].species == "H2" &&
            ring_opening.product_groups.at(0).at(0).species == "NP6",
            "Reaction 12 must retain its source's one-way ring-opening direction");
    const auto& hydrogenolysis = network.reactions.at(50);
    require(hydrogenolysis.product_groups.size() == 3, "Reaction 51 must preserve three alternative product channels");
    const auto& propane = hydrogenolysis.product_groups.at(2);
    require(propane.size() == 1 && propane[0].species == "P3" && propane[0].coefficient == 2,
            "Reaction 51's third alternative must be two propane molecules");
    const auto audit = ccr::audit_elements(network);
    std::size_t balanced = 0;
    std::size_t pending = 0;
    std::size_t imbalanced = 0;
    for (const auto& row : audit) {
        if (!row.evaluable) ++pending;
        else if (std::abs(row.carbon_residual) < 1e-12 && std::abs(row.hydrogen_residual) < 1e-12) ++balanced;
        else ++imbalanced;
    }
    require(pending == 3, "Only the three EXT1 sets should be unresolved in this source");
    require(imbalanced == 0 && balanced == 265, "Expected all 59 simple and 206 alternative channels to balance");
    std::cout << "Source: " << network.species.size() << " species, " << network.reactions.size()
              << " reactions, " << reversible << " reversible, " << groups << " EXTGRP, " << sets
              << " EXT1; " << balanced << " balanced channels, " << pending << " unresolved sets.\n";
}

}  // namespace

int main(int argc, char** argv) {
    try {
        if (argc != 2) throw std::runtime_error("Usage: network_tests <at_catref.mch>");
        synthetic_checks();
        source_checks(argv[1]);
        std::cout << "All network parser and audit checks passed.\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "Test failure: " << error.what() << '\n';
        return 1;
    }
}

#include "user7_audit.hpp"
#include "model/products.hpp"
#include "model/user7.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <iomanip>
#include <regex>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace ccr {
namespace {

std::string upper(std::string value) {
    std::transform(value.begin(), value.end(), value.begin(), [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
    return value;
}

struct PolymerizationReaction { const Reaction* source; std::string aromatic, paraffin; };

PolymerizationReaction classify(const Reaction& reaction) {
    const auto invalid = [&] { return std::runtime_error("Unsupported USER7 mechanism: " + reaction.name); };
    if (reaction.reversible || reaction.kind != ReactionKind::simple || reaction.reactants.size() != 2 ||
        reaction.product_groups.size() != 1 || reaction.product_groups[0].size() != 2) throw invalid();
    std::string aromatic, paraffin, product;
    bool hydrogen = false;
    for (const auto& term : reaction.reactants) {
        if (term.coefficient != 1) throw invalid();
        if (std::regex_match(upper(term.species), std::regex("A[78]"))) aromatic = term.species;
        else if (std::regex_match(upper(term.species), std::regex("P[2-5]"))) paraffin = term.species;
        else throw invalid();
    }
    if (aromatic.empty() || paraffin.empty()) throw invalid();
    const int carbon = std::stoi(aromatic.substr(1)) + std::stoi(paraffin.substr(1));
    if (carbon < 10 || carbon > 12) throw invalid();
    for (const auto& term : reaction.product_groups[0]) {
        if (term.coefficient != 1) throw invalid();
        if (upper(term.species) == "H2") hydrogen = true;
        else if (upper(term.species) == "A" + std::to_string(carbon)) product = term.species;
        else throw invalid();
    }
    if (!hydrogen || product.empty()) throw invalid();
    return {&reaction, aromatic, paraffin};
}

std::string rate_name(const Snapshot& snapshot, const std::string& prefix, const std::string& reaction, const std::string& node) {
    const auto a = prefix + "RATE_" + reaction + "_" + node, b = prefix + "RATE_" + reaction + node;
    const bool first = snapshot.variables.count(a) != 0, second = snapshot.variables.count(b) != 0;
    if (first == second) throw std::runtime_error("Missing or ambiguous USER7 RATE variable: " + reaction + node);
    return first ? a : b;
}

double partial_pressure_Pa(const Snapshot& snapshot, const std::string& name) {
    const auto& variable = snapshot.variables.at(name);
    if (variable.units.empty() || variable.units == "*" || snapshot.format == "validated_binary_OOMF_internal_units") return variable.value;
    return snapshot.pressure_Pa(name);
}

std::string invalid_composition(const User7State& state) {
    if (!std::isfinite(state.aromatic_mole_fraction) || !std::isfinite(state.paraffin_mole_fraction)) return "nonfinite_fraction";
    if (state.aromatic_mole_fraction < 0 || state.paraffin_mole_fraction < 0) return "negative_fraction";
    if (state.paraffin_mole_fraction == 0) return "zero_paraffin_outside_validated_domain";
    if (state.aromatic_mole_fraction + state.paraffin_mole_fraction > 1 + 1e-12) return "fractions_exceed_unity";
    return {};
}

} // namespace

User7AuditSummary audit_user7_snapshot(const Network& network, const Snapshot& snapshot, std::ostream& report) {
    if (upper(network.driving_force_unit) != "PA" || upper(network.rate_constant_time_scale) != "H") {
        throw std::runtime_error("USER7 requires verified Pa driving-force and hour time-scale declarations.");
    }
    User7AuditSummary summary;
    std::vector<PolymerizationReaction> reactions;
    std::set<std::size_t> indices;
    for (const auto& reaction : network.reactions) {
        if (reaction.user_class != 7) continue;
        reactions.push_back(classify(reaction)); indices.insert(reaction.index);
        summary.checks_by_reaction[upper(reaction.name)] = 0;
        summary.exclusions_by_reaction[upper(reaction.name)] = 0;
    }
    if (reactions.empty()) throw std::runtime_error("No USER7 reactions in mechanism.");
    summary.reactions = reactions.size();
    for (const auto& balance : audit_elements(network)) {
        if (!indices.count(balance.reaction_index)) continue;
        if (!balance.evaluable || std::abs(balance.carbon_residual) > 1e-12 || std::abs(balance.hydrogen_residual) > 1e-12) {
            throw std::runtime_error("Unbalanced USER7 channel.");
        }
        ++summary.balanced_channels;
    }
    // USER7 rates are ~1e-14: the previous 1e-10 absolute threshold would
    // accept an identically zero implementation. Keep relative tolerance but
    // tighten the absolute part; other classes retain their existing checks.
    constexpr double absolute_tolerance = 1e-20, gross_relative_tolerance = 1e-5;
    report << std::setprecision(16)
           << "USER7 POLYMERIZATION - zero adsorption branch\n"
           << "Rate inferred from declarations/profiles; original USER7 body is unavailable.\n"
           << "A+P => heavier A+H2: bulk_density/3600 * activities * (P/P_REF)^P_MULT_EXPON_RIN * k*yA.\n"
           << "Activities: GLOBAL_ACTIVITY, CATACT_ACT, ACID_ACT, POLY_ACT and ACT_DISTN. No extra metal or paraffin multiplier.\n"
           << "Paraffin is consumed stoichiometrically; zero paraffin is outside the verified domain and is rejected.\n"
           << "No exported KFWD, KEQ or RATE enters the prediction; RATE is only the comparison target.\n"
           << "Rate/source basis inferred as kmol/(m3 loaded bed * s); mole fractions use model P_component/P_total.\n"
           << "All eight ADS_AC_*/ADS_ME_* must be zero; PP_POLY_FACT=-1; inverse adsorption checked separately at 1e-6.\n"
           << "Stricter USER7 criterion: abs error <= " << absolute_tolerance << " OR error/forward <= " << gross_relative_tolerance << ".\n"
           << "Other classes retain 1e-10 absolute tolerance. Tightening here prevents negligible-rate false positives.\n"
           << "No source fractions are clipped or normalized; shared spline endpoints count per exported representation.\n"
           << "Local validation is not reactor outlet validation. Snapshot format: " << snapshot.format
           << "\nUnits inherited: " << snapshot.inherited_unit_count << '\n';
    if (!snapshot.units_reference.empty()) report << "Units reference: " << snapshot.units_reference << '\n';
    report << "\nBed\tNode\tReaction\tT_K\tP_Pa\ty_A\ty_paraffin\tPredicted_net\tHYSYS_RATE\tAbs_error\tNet_rel_error\tGross_rel_error\tStatus\tComponent_sources\n";

    for (int bed = 1; bed <= 3; ++bed) {
        const auto prefix = "RXR" + std::to_string(bed) + ".RXR.BLK.";
        for (const auto* key : {"ADS_AC_H2", "ADS_AC_C6M", "ADS_AC_PAR", "ADS_AC_NAP", "ADS_AC_ARO", "ADS_ME_PAR", "ADS_ME_NAP", "ADS_ME_ARO"}) {
            if (snapshot.value(prefix + key) != 0) throw std::runtime_error("Unsupported nonzero adsorption: " + std::string(key));
        }
        if (snapshot.value(prefix + "PP_POLY_FACT") != -1) throw std::runtime_error("Unsupported USER7 partial-pressure branch.");
        std::set<std::pair<int, int>> nodes;
        const std::regex pattern("^RXR" + std::to_string(bed) + R"(\.RXR\.BLK\.TEMP_\[([0-9]+)_([0-9]+)\]$)");
        for (const auto& [name, variable] : snapshot.variables) {
            (void)variable;
            std::smatch match;
            if (std::regex_match(name, match, pattern)) nodes.emplace(std::stoi(match[1].str()), std::stoi(match[2].str()));
        }
        if (nodes.empty()) throw std::runtime_error("No USER7 spline nodes for bed " + std::to_string(bed));
        for (const auto& [interval, point] : nodes) {
            const auto node = "[" + std::to_string(interval) + "_" + std::to_string(point) + "]";
            for (const auto* key : {"INV_P_H2_ADS_AC_", "INV_ADS_ME_"}) {
                const double residual = std::abs(snapshot.value(prefix + key + node) - 1);
                summary.max_exported_inverse_adsorption_residual = std::max(summary.max_exported_inverse_adsorption_residual, residual);
                if (residual > 1e-6) throw std::runtime_error("Exported inverse adsorption contradicts the zero-adsorption branch.");
            }
            User7State state;
            state.temperature_K = snapshot.temperature_K(prefix + "TEMP_" + node);
            state.pressure_Pa = snapshot.pressure_Pa(prefix + "PRES_" + node);
            if (!std::isfinite(state.pressure_Pa) || state.pressure_Pa <= 0) throw std::runtime_error("Invalid USER7 total pressure.");
            state.particle_density_kg_m3 = snapshot.density_kg_m3(prefix + "PARTICLE_DENSITY");
            state.void_fraction = snapshot.value(prefix + "VOID_FRACTION");
            User7Factors factors;
            factors.reference_pressure_Pa = snapshot.value(prefix + "P_REF");
            factors.pressure_exponent = snapshot.value(prefix + "P_MULT_EXPON_RIN");
            factors.global_activity = snapshot.value(prefix + "GLOBAL_ACTIVITY");
            factors.catalyst_activity = snapshot.value(prefix + "CATACT_ACT");
            factors.acid_activity = snapshot.value(prefix + "ACID_ACT");
            factors.polymerization_activity = snapshot.value(prefix + "POLY_ACT");
            factors.activity_distribution = snapshot.value(prefix + "ACT_DISTN_" + node);
            for (const auto& reaction : reactions) {
                const auto key = upper(reaction.source->name);
                state.aromatic_mole_fraction = partial_pressure_Pa(snapshot, prefix + "P_" + reaction.aromatic + "_" + node) / state.pressure_Pa;
                state.paraffin_mole_fraction = partial_pressure_Pa(snapshot, prefix + "P_" + reaction.paraffin + "_" + node) / state.pressure_Pa;
                const double observed = snapshot.value(rate_name(snapshot, prefix, key, node));
                ++summary.candidates;
                report << bed << '\t' << node << '\t' << key << '\t' << state.temperature_K << '\t' << state.pressure_Pa
                       << '\t' << state.aromatic_mole_fraction << '\t' << state.paraffin_mole_fraction;
                const auto reason = invalid_composition(state);
                if (!reason.empty()) {
                    ++summary.excluded_invalid_states;
                    ++summary.exclusions_by_reaction.at(key);
                    report << "\tnot_evaluated\t" << observed << "\tNA\tNA\tNA\texcluded_invalid_state:" << reason << "\tNA\n";
                    continue;
                }
                const ArrheniusParameters arrhenius{snapshot.value(prefix + "LN_A_" + key), 1000*snapshot.value(prefix + "EA_OVER_R_" + key)};
                const auto rate = user7_zero_adsorption_rate(arrhenius, state, factors);
                const auto sources = component_source_terms(*reaction.source, {1}, rate.net_kmol_m3_bed_s);
                ++summary.source_term_evaluations;
                const double absolute = std::abs(rate.net_kmol_m3_bed_s - observed);
                const double net_relative = absolute / std::max({std::abs(rate.net_kmol_m3_bed_s), std::abs(observed), 1e-300});
                const double gross_relative = absolute / std::max(rate.gross_kmol_m3_bed_s, 1e-300);
                const bool mismatch = absolute > absolute_tolerance && gross_relative > gross_relative_tolerance;
                ++summary.checks; ++summary.checks_by_reaction.at(key);
                summary.negative_reference_rates += observed < 0 ? 1 : 0;
                summary.mismatches += mismatch ? 1 : 0;
                summary.max_absolute_error = std::max(summary.max_absolute_error, absolute);
                summary.max_net_relative_error = std::max(summary.max_net_relative_error, net_relative);
                summary.max_gross_relative_error = std::max(summary.max_gross_relative_error, gross_relative);
                report << '\t' << rate.net_kmol_m3_bed_s << '\t' << observed << '\t' << absolute << '\t' << net_relative
                       << '\t' << gross_relative << '\t' << (mismatch ? "difference" : "within_tolerance") << '\t';
                bool first = true;
                for (const auto& [species, value] : sources) {
                    if (!first) report << ';';
                    first = false;
                    report << species << '=' << value;
                }
                report << '\n';
            }
        }
    }
    report << "\nSUMMARY\nIrreversible USER7 reactions: " << summary.reactions
           << "\nBalanced product channels: " << summary.balanced_channels
           << "\nCandidate comparisons: " << summary.candidates << "\nUSER7 rate checks: " << summary.checks
           << "\nComponent source evaluations: " << summary.source_term_evaluations
           << "\nExcluded invalid states: " << summary.excluded_invalid_states
           << "\nNegative reference RATE values retained: " << summary.negative_reference_rates
           << "\nRate differences exceeding stricter tolerances: " << summary.mismatches
           << "\nMax absolute rate error: " << summary.max_absolute_error
           << "\nMax net relative rate error: " << summary.max_net_relative_error
           << "\nMax gross relative rate error: " << summary.max_gross_relative_error
           << "\nMax exported inverse-adsorption residual from 1: " << summary.max_exported_inverse_adsorption_residual
           << "\n\nReaction\tEvaluated\tExcluded_invalid\n";
    for (const auto& [name, count] : summary.checks_by_reaction) report << name << '\t' << count << '\t' << summary.exclusions_by_reaction.at(name) << '\n';
    if (!report) throw std::runtime_error("Failed to write USER7 audit.");
    return summary;
}

} // namespace ccr

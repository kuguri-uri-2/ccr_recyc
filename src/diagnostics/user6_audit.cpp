#include "user6_audit.hpp"
#include "model/products.hpp"
#include "model/user6.hpp"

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

struct HydrocrackingReaction {
    const Reaction* source;
    std::string hydrocarbon;
    std::string pathway_variable;
};

HydrocrackingReaction classify(const Reaction& reaction) {
    const auto invalid = [&] { return std::runtime_error("Unsupported USER6 mechanism: " + reaction.name); };
    if (reaction.reversible || reaction.kind == ReactionKind::extended_species_set || reaction.reactants.size() != 2 ||
        reaction.product_groups.empty()) throw invalid();
    bool hydrogen = false;
    std::string hydrocarbon;
    for (const auto& term : reaction.reactants) {
        if (term.coefficient != 1) throw invalid();
        if (upper(term.species) == "H2") hydrogen = true;
        else hydrocarbon = term.species;
    }
    if (!hydrogen || !std::regex_match(upper(hydrocarbon), std::regex(R"((P|MBP|SBP|NP|IP|A)[0-9]+)"))) throw invalid();
    const auto key = upper(reaction.name);
    if (upper(hydrocarbon).front() == 'A') {
        if (key == upper(hydrocarbon) + "HYDROCDE") return {&reaction, hydrocarbon, "HYDCRACDE_ACT"};
    } else if (key == upper(hydrocarbon) + "HYDROC") return {&reaction, hydrocarbon, "HYDCRAC_ACT"};
    throw invalid();
}

std::string rate_name(const Snapshot& snapshot, const std::string& prefix, const std::string& reaction, const std::string& node) {
    const auto a = prefix + "RATE_" + reaction + "_" + node;
    const auto b = prefix + "RATE_" + reaction + node;
    const bool first = snapshot.variables.count(a) != 0, second = snapshot.variables.count(b) != 0;
    if (first == second) throw std::runtime_error("Missing or ambiguous USER6 RATE variable: " + reaction + node);
    return first ? a : b;
}

double partial_pressure_Pa(const Snapshot& snapshot, const std::string& name) {
    const auto& variable = snapshot.variables.at(name);
    if (variable.units.empty() || variable.units == "*" || snapshot.format == "validated_binary_OOMF_internal_units") return variable.value;
    return snapshot.pressure_Pa(name);
}

std::string invalid_composition(const User6State& state) {
    if (!std::isfinite(state.hydrocarbon_mole_fraction) || !std::isfinite(state.hydrogen_mole_fraction)) return "nonfinite_fraction";
    if (state.hydrocarbon_mole_fraction < 0 || state.hydrogen_mole_fraction < 0) return "negative_fraction";
    if (state.hydrogen_mole_fraction == 0) return "zero_hydrogen_outside_validated_domain";
    if (state.hydrocarbon_mole_fraction + state.hydrogen_mole_fraction > 1 + 1e-12) return "fractions_exceed_unity";
    return {};
}

} // namespace

User6AuditSummary audit_user6_snapshot(const Network& network, const Snapshot& snapshot, std::ostream& report) {
    if (upper(network.driving_force_unit) != "PA" || upper(network.rate_constant_time_scale) != "H") {
        throw std::runtime_error("USER6 requires the verified Pa driving-force and hour time-scale declarations.");
    }
    User6AuditSummary summary;
    std::vector<HydrocrackingReaction> reactions;
    std::set<std::size_t> indices;
    for (const auto& reaction : network.reactions) {
        if (reaction.user_class != 6) continue;
        reactions.push_back(classify(reaction));
        indices.insert(reaction.index);
        if (reaction.kind == ReactionKind::product_groups) ++summary.grouped_reactions;
        else ++summary.simple_reactions;
        summary.checks_by_reaction[upper(reaction.name)] = 0;
        summary.exclusions_by_reaction[upper(reaction.name)] = 0;
    }
    if (reactions.empty()) throw std::runtime_error("No USER6 reactions in mechanism.");
    summary.reactions = reactions.size();
    for (const auto& balance : audit_elements(network)) {
        if (!indices.count(balance.reaction_index)) continue;
        if (!balance.evaluable || std::abs(balance.carbon_residual) > 1e-12 || std::abs(balance.hydrogen_residual) > 1e-12) {
            throw std::runtime_error("Unbalanced or unknown USER6 product channel.");
        }
        ++summary.balanced_channels;
    }
    constexpr double absolute_tolerance = 1e-10, gross_relative_tolerance = 1e-5;
    report << std::setprecision(16)
           << "USER6 HYDROCRACKING - zero adsorption branch, active selectivity parameters\n"
           << "Rate formula inferred from declarations and profiles; original USER6 body is unavailable.\n"
           << "HC+H2 => products: bulk_density/3600 * activities * (P/P_REF)^P_MULT_EXPON_HC * k*yHC.\n"
           << "Activities: GLOBAL_ACTIVITY, CATACT_ACT, ACID_ACT, ACT_DISTN and HYDCRAC_ACT or HYDCRACDE_ACT.\n"
           << "No exported KFWD, KEQ or RATE enters the rate prediction; RATE is only the comparison target.\n"
           << "Rate basis inferred as kmol/(m3 loaded bed * s). Mole fractions use P_component/P_total.\n"
           << "All eight ADS_AC_*/ADS_ME_* must be zero; PP_HC_FACT=-1. Inverse adsorption checked separately at 1e-6.\n"
           << "PGRP values are active calibration INPUTS; LightEndTuning->PGRP is NOT implemented or validated.\n"
           << "Explicit selectivity-only roundoff import: min >= -1e-12 and abs(sum-1)<=1e-12;\n"
           << "negative roundoff values become zero, then positive weights are normalized. Every raw value/change is reported.\n"
           << "This import policy is never applied to stream fractions or reference rates.\n"
           << "CPC is independently aggregated from input weights and stoichiometry; CPC is a comparison target only.\n"
           << "Reactants are consumed once per event. Alternative channels share the total rate.\n"
           << "Numerical rate criterion: abs error <= " << absolute_tolerance << " OR error/forward <= " << gross_relative_tolerance << ".\n"
           << "CPC absolute comparison tolerance: 1e-12. Shared spline endpoints are counted per exported representation.\n"
           << "Predicted irreversible rates stay nonnegative; negative exported RATE values are preserved in diagnostics.\n"
           << "H2 is consumed stoichiometrically but has no extra rate multiplier in this branch.\n"
           << "Validation uses supplied hydrogen-rich states; zero H2 is rejected, not extrapolated. No reactor integration.\n"
           << "Snapshot format: " << snapshot.format << "\nUnits inherited: " << snapshot.inherited_unit_count << '\n';
    if (!snapshot.units_reference.empty()) report << "Units reference: " << snapshot.units_reference << '\n';

    for (int bed = 1; bed <= 3; ++bed) {
        const auto prefix = "RXR" + std::to_string(bed) + ".RXR.BLK.";
        for (const auto* key : {"ADS_AC_H2", "ADS_AC_C6M", "ADS_AC_PAR", "ADS_AC_NAP", "ADS_AC_ARO", "ADS_ME_PAR", "ADS_ME_NAP", "ADS_ME_ARO"}) {
            if (snapshot.value(prefix + key) != 0) throw std::runtime_error("Unsupported nonzero adsorption: " + std::string(key));
        }
        if (snapshot.value(prefix + "PP_HC_FACT") != -1) throw std::runtime_error("Unsupported USER6 partial-pressure branch.");
        std::vector<std::vector<double>> fractions;
        report << "\nSELECTIVITY_INPUTS\nBed\tReaction\tGroup\tRaw\tImported\tChange\n";
        for (const auto& reaction : reactions) {
            const auto key = upper(reaction.source->name);
            std::vector<double> raw;
            if (reaction.source->kind == ReactionKind::simple) raw = {1};
            else {
                for (std::size_t i = 0; i < reaction.source->product_groups.size(); ++i) {
                    raw.push_back(snapshot.value(prefix + key + "_PGRP_" + std::to_string(i + 1)));
                    ++summary.selectivity_parameter_values;
                }
            }
            const auto imported = import_selectivity_roundoff(raw);
            fractions.push_back(imported.fractions);
            summary.negative_selectivity_roundoff_values += imported.negative_roundoff_values;
            summary.max_selectivity_import_change = std::max(summary.max_selectivity_import_change, imported.max_absolute_change);
            for (std::size_t i = 0; i < raw.size(); ++i) report << bed << '\t' << key << '\t' << i + 1 << '\t' << raw[i] << '\t'
                << imported.fractions[i] << '\t' << imported.fractions[i] - raw[i] << '\n';
        }
        report << "\nPRODUCT_COEFFICIENTS\nBed\tReaction\tSpecies\tCalculated\tHYSYS_CPC\tAbs_error\tStatus\n";
        for (std::size_t i = 0; i < reactions.size(); ++i) {
            const auto& reaction = reactions[i];
            const auto key = upper(reaction.source->name);
            const auto coefficients = product_coefficients(*reaction.source, fractions[i]);
            for (const auto& [species, coefficient] : coefficients) {
                report << bed << '\t' << key << '\t' << species << '\t' << coefficient;
                if (reaction.source->kind == ReactionKind::simple) { report << "\tNA\tNA\tliteral_stoichiometry\n"; continue; }
                const double target = snapshot.value(prefix + key + "_" + species + "_CPC");
                const double error = std::abs(coefficient - target);
                ++summary.product_coefficient_checks;
                summary.product_coefficient_mismatches += error > 1e-12 ? 1 : 0;
                summary.max_product_coefficient_error = std::max(summary.max_product_coefficient_error, error);
                report << '\t' << target << '\t' << error << '\t' << (error > 1e-12 ? "difference" : "within_tolerance") << '\n';
            }
        }
        std::set<std::pair<int, int>> nodes;
        const std::regex pattern("^RXR" + std::to_string(bed) + R"(\.RXR\.BLK\.TEMP_\[([0-9]+)_([0-9]+)\]$)");
        for (const auto& [name, variable] : snapshot.variables) {
            (void)variable;
            std::smatch match;
            if (std::regex_match(name, match, pattern)) nodes.emplace(std::stoi(match[1].str()), std::stoi(match[2].str()));
        }
        if (nodes.empty()) throw std::runtime_error("No spline nodes for USER6 bed " + std::to_string(bed));
        report << "\nLOCAL_RATES\nBed\tNode\tReaction\tT_K\tP_Pa\ty_HC\ty_H2\tPredicted_net\tHYSYS_RATE"
               << "\tAbs_error\tNet_rel_error\tGross_rel_error\tStatus\tComponent_sources\n";
        for (const auto& [interval, point] : nodes) {
            const auto node = "[" + std::to_string(interval) + "_" + std::to_string(point) + "]";
            for (const auto* key : {"INV_P_H2_ADS_AC_", "INV_ADS_ME_"}) {
                const double residual = std::abs(snapshot.value(prefix + key + node) - 1);
                summary.max_exported_inverse_adsorption_residual = std::max(summary.max_exported_inverse_adsorption_residual, residual);
                if (residual > 1e-6) throw std::runtime_error("Exported inverse adsorption contradicts the zero-adsorption branch.");
            }
            User6State state;
            state.temperature_K = snapshot.temperature_K(prefix + "TEMP_" + node);
            state.pressure_Pa = snapshot.pressure_Pa(prefix + "PRES_" + node);
            if (!std::isfinite(state.pressure_Pa) || state.pressure_Pa <= 0) throw std::runtime_error("Invalid USER6 total pressure.");
            state.particle_density_kg_m3 = snapshot.density_kg_m3(prefix + "PARTICLE_DENSITY");
            state.void_fraction = snapshot.value(prefix + "VOID_FRACTION");
            state.hydrogen_mole_fraction = partial_pressure_Pa(snapshot, prefix + "P_H2_" + node) / state.pressure_Pa;
            User6Factors factors;
            factors.reference_pressure_Pa = snapshot.value(prefix + "P_REF");
            factors.pressure_exponent = snapshot.value(prefix + "P_MULT_EXPON_HC");
            factors.global_activity = snapshot.value(prefix + "GLOBAL_ACTIVITY");
            factors.catalyst_activity = snapshot.value(prefix + "CATACT_ACT");
            factors.acid_activity = snapshot.value(prefix + "ACID_ACT");
            factors.activity_distribution = snapshot.value(prefix + "ACT_DISTN_" + node);
            for (std::size_t i = 0; i < reactions.size(); ++i) {
                const auto& reaction = reactions[i];
                const auto key = upper(reaction.source->name);
                state.hydrocarbon_mole_fraction = partial_pressure_Pa(snapshot, prefix + "P_" + reaction.hydrocarbon + "_" + node) / state.pressure_Pa;
                factors.pathway_activity = snapshot.value(prefix + reaction.pathway_variable);
                const double observed = snapshot.value(rate_name(snapshot, prefix, key, node));
                ++summary.candidates;
                report << bed << '\t' << node << '\t' << key << '\t' << state.temperature_K << '\t' << state.pressure_Pa
                       << '\t' << state.hydrocarbon_mole_fraction << '\t' << state.hydrogen_mole_fraction;
                const auto reason = invalid_composition(state);
                if (!reason.empty()) {
                    ++summary.excluded_invalid_states;
                    ++summary.exclusions_by_reaction.at(key);
                    report << "\tnot_evaluated\t" << observed << "\tNA\tNA\tNA\texcluded_invalid_state:" << reason << "\tNA\n";
                    continue;
                }
                const ArrheniusParameters arrhenius{snapshot.value(prefix + "LN_A_" + key), 1000 * snapshot.value(prefix + "EA_OVER_R_" + key)};
                const auto rate = user6_zero_adsorption_rate(arrhenius, state, factors);
                const auto sources = component_source_terms(*reaction.source, fractions[i], rate.net_kmol_m3_bed_s);
                ++summary.source_term_evaluations;
                const double absolute = std::abs(rate.net_kmol_m3_bed_s - observed);
                const double net_relative = absolute / std::max({std::abs(rate.net_kmol_m3_bed_s), std::abs(observed), 1e-300});
                const double gross_relative = absolute / std::max(rate.gross_kmol_m3_bed_s, 1e-300);
                const bool mismatch = absolute > absolute_tolerance && gross_relative > gross_relative_tolerance;
                ++summary.checks;
                ++summary.checks_by_reaction.at(key);
                summary.mismatches += mismatch ? 1 : 0;
                summary.negative_reference_rates += observed < 0 ? 1 : 0;
                if (observed < 0) summary.max_absolute_negative_reference_rate = std::max(summary.max_absolute_negative_reference_rate, -observed);
                summary.max_absolute_error = std::max(summary.max_absolute_error, absolute);
                summary.max_net_relative_error = std::max(summary.max_net_relative_error, net_relative);
                summary.max_gross_relative_error = std::max(summary.max_gross_relative_error, gross_relative);
                const auto status = mismatch ? "difference" : (observed < 0 ? "near_zero_negative_reference" : "within_tolerance");
                report << '\t' << rate.net_kmol_m3_bed_s << '\t' << observed << '\t' << absolute << '\t' << net_relative
                       << '\t' << gross_relative << '\t' << status << '\t';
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
    report << "\nSUMMARY\nIrreversible USER6 reactions: " << summary.reactions
           << "\nEXTGRP reactions: " << summary.grouped_reactions << "\nSimple reactions: " << summary.simple_reactions
           << "\nBalanced product channels: " << summary.balanced_channels
           << "\nCandidate comparisons: " << summary.candidates << "\nUSER6 rate checks: " << summary.checks
           << "\nComponent source evaluations: " << summary.source_term_evaluations
           << "\nExcluded invalid states: " << summary.excluded_invalid_states
           << "\nNegative reference RATE values retained: " << summary.negative_reference_rates
           << "\nMax absolute negative reference RATE: " << summary.max_absolute_negative_reference_rate
           << "\nRate differences exceeding combined tolerances: " << summary.mismatches
           << "\nMax absolute rate error: " << summary.max_absolute_error
           << "\nMax net relative rate error: " << summary.max_net_relative_error
           << "\nMax gross relative rate error: " << summary.max_gross_relative_error
           << "\nProduct coefficient checks: " << summary.product_coefficient_checks
           << "\nProduct coefficient differences: " << summary.product_coefficient_mismatches
           << "\nMax product coefficient error: " << summary.max_product_coefficient_error
           << "\nActive selectivity input values: " << summary.selectivity_parameter_values
           << "\nNegative selectivity roundoff input values: " << summary.negative_selectivity_roundoff_values
           << "\nMax explicit selectivity import change: " << summary.max_selectivity_import_change
           << "\nMax exported inverse-adsorption residual from 1: " << summary.max_exported_inverse_adsorption_residual << '\n';
    report << "\nReaction\tEvaluated\tExcluded_invalid\n";
    for (const auto& [name, count] : summary.checks_by_reaction) report << name << '\t' << count << '\t' << summary.exclusions_by_reaction.at(name) << '\n';
    if (!report) throw std::runtime_error("Failed to write USER6 audit.");
    return summary;
}

} // namespace ccr

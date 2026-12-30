#include "user3_audit.hpp"
#include "model/user3.hpp"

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

void check_stoichiometry(const Reaction& reaction) {
    const auto invalid = [&] { return std::runtime_error("Unsupported USER3 stoichiometry: " + reaction.name); };
    if (!reaction.reversible || reaction.kind != ReactionKind::simple || reaction.reactants.size() != 1 ||
        reaction.product_groups.size() != 1 || reaction.product_groups[0].size() != 1 ||
        reaction.reactants[0].coefficient != 1 || reaction.product_groups[0][0].coefficient != 1) throw invalid();
    std::smatch reactant, product;
    const std::string left = upper(reaction.reactants[0].species);
    const std::string right = upper(reaction.product_groups[0][0].species);
    if (!std::regex_match(left, reactant, std::regex(R"(5N(6|7|8|9|10|11))")) ||
        !std::regex_match(right, product, std::regex(R"(6N(6|7|8|9|10|11))")) ||
        reactant[1].str() != product[1].str()) throw invalid();
}

double partial_pressure_Pa(const Snapshot& snapshot, const std::string& name) {
    const auto& variable = snapshot.variables.at(name);
    // Untyped P_* uses the mechanism's checked Pa declaration. Negative source
    // values are retained for diagnostics, never clipped into a physical state.
    if (variable.units.empty() || variable.units == "*" || snapshot.format == "validated_binary_OOMF_internal_units") return variable.value;
    return snapshot.pressure_Pa(name);
}

std::string invalid_composition(const User3State& state) {
    if (!std::isfinite(state.five_membered_mole_fraction) || !std::isfinite(state.six_membered_mole_fraction)) return "nonfinite_fraction";
    if (state.five_membered_mole_fraction < 0 || state.six_membered_mole_fraction < 0) return "negative_fraction";
    if (state.five_membered_mole_fraction + state.six_membered_mole_fraction > 1 + 1e-12) return "fractions_exceed_unity";
    return {};
}

} // namespace

User3AuditSummary audit_user3_snapshot(const Network& network, const Snapshot& snapshot, std::ostream& report) {
    if (upper(network.driving_force_unit) != "PA" || upper(network.rate_constant_time_scale) != "H") {
        throw std::runtime_error("USER3 requires the verified Pa driving-force and hour time-scale declarations.");
    }
    std::vector<const Reaction*> reactions;
    User3AuditSummary summary;
    for (const auto& reaction : network.reactions) {
        if (reaction.user_class != 3) continue;
        check_stoichiometry(reaction);
        reactions.push_back(&reaction);
        const auto key = upper(reaction.name);
        summary.checks_by_reaction[key] = 0;
        summary.exclusions_by_reaction[key] = 0;
        summary.mismatches_by_reaction[key] = 0;
    }
    if (reactions.empty()) throw std::runtime_error("No USER3 reactions in the mechanism.");
    summary.reactions = reactions.size();
    constexpr double absolute_tolerance = 1e-10, gross_relative_tolerance = 1e-5;
    report << std::setprecision(16)
           << "USER3 RING EXPANSION - zero acid and metal adsorption branch\n"
           << "Formula inferred from mechanism declarations and exported profiles; original USER3 body is unavailable.\n"
           << "5Nn <=> 6Nn (n=6..11): scale*k*(y5-y6/Keq); no hydrogen stoichiometry or extra H2 rate multiplier.\n"
           << "Predictions use active ln(A), Ea/R, equilibrium coefficients, activities and local state.\n"
           << "No exported KFWD, KEQ or RATE is used to calculate the prediction; RATE is only the comparison target.\n"
           << "Scale includes bulk catalyst density/3600, (P/P_REF)^P_MULT_EXPON_RIN,\n"
           << "GLOBAL_ACTIVITY, CATACT_ACT, RINGEXP_ACT and ACT_DISTN; no extra ACID_ACT/METAL_ACT.\n"
           << "Rate basis inferred as kmol/(m3 loaded bed * s). Mole fractions = model partial pressure / total pressure.\n"
           << "All eight ADS_AC_*/ADS_ME_* must equal zero. PP_RINGEX_FACT=-1.\n"
           << "Theoretical inverse adsorption is 1; exported residuals checked separately (1e-6), never used in prediction.\n"
           << "Coverage: all exported spline representations, including shared interval endpoints.\n"
           << "Invalid source compositions are recorded and excluded without clipping or normalization.\n"
           << "Numerical comparison: abs error <= " << absolute_tolerance << " OR error/(forward+reverse) <= "
           << gross_relative_tolerance << ". Tolerances are unchanged from USER1/USER2.\n"
           << "Local rate validation does not establish reactor outlet accuracy or validity outside these profiles.\n"
           << "Snapshot format: " << snapshot.format << "\nUnits inherited: " << snapshot.inherited_unit_count << '\n';
    if (!snapshot.units_reference.empty()) report << "Units reference: " << snapshot.units_reference << '\n';
    report << "\nBed\tNode\tReaction\tT_K\tP_Pa\ty_5N\ty_6N\tPredicted_net\tHYSYS_RATE"
           << "\tForward\tReverse\tAbs_error\tNet_rel_error\tGross_rel_error\tStatus\n";

    for (int bed = 1; bed <= 3; ++bed) {
        const std::string prefix = "RXR" + std::to_string(bed) + ".RXR.BLK.";
        for (const auto* key : {"ADS_AC_H2", "ADS_AC_C6M", "ADS_AC_PAR", "ADS_AC_NAP", "ADS_AC_ARO",
                                "ADS_ME_PAR", "ADS_ME_NAP", "ADS_ME_ARO"}) {
            if (snapshot.value(prefix + key) != 0) throw std::runtime_error("Unsupported nonzero adsorption coefficient: " + std::string(key));
        }
        if (snapshot.value(prefix + "PP_RINGEX_FACT") != -1) throw std::runtime_error("Unsupported USER3 partial-pressure branch.");
        const double density = snapshot.density_kg_m3(prefix + "PARTICLE_DENSITY");
        const double void_fraction = snapshot.value(prefix + "VOID_FRACTION");
        std::set<std::pair<int, int>> nodes;
        const std::regex pattern("^RXR" + std::to_string(bed) + R"(\.RXR\.BLK\.TEMP_\[([0-9]+)_([0-9]+)\]$)");
        for (const auto& [name, variable] : snapshot.variables) {
            (void)variable;
            std::smatch match;
            if (std::regex_match(name, match, pattern)) nodes.emplace(std::stoi(match[1].str()), std::stoi(match[2].str()));
        }
        if (nodes.empty()) throw std::runtime_error("No spline nodes for USER3 bed " + std::to_string(bed));
        for (const auto& [interval, point] : nodes) {
            const std::string node = "[" + std::to_string(interval) + "_" + std::to_string(point) + "]";
            for (const auto* key : {"INV_P_H2_ADS_AC_", "INV_ADS_ME_"}) {
                const double residual = std::abs(snapshot.value(prefix + key + node) - 1);
                summary.max_exported_inverse_adsorption_residual = std::max(summary.max_exported_inverse_adsorption_residual, residual);
                if (residual > 1e-6) throw std::runtime_error("Exported inverse adsorption is inconsistent with the zero-adsorption branch.");
            }
            User3State state;
            state.temperature_K = snapshot.temperature_K(prefix + "TEMP_" + node);
            state.pressure_Pa = snapshot.pressure_Pa(prefix + "PRES_" + node);
            if (!std::isfinite(state.pressure_Pa) || state.pressure_Pa <= 0) throw std::runtime_error("Invalid USER3 total pressure.");
            state.particle_density_kg_m3 = density;
            state.void_fraction = void_fraction;
            User3Factors factors;
            factors.reference_pressure_Pa = snapshot.value(prefix + "P_REF");
            factors.pressure_exponent = snapshot.value(prefix + "P_MULT_EXPON_RIN");
            factors.global_activity = snapshot.value(prefix + "GLOBAL_ACTIVITY");
            factors.catalyst_activity = snapshot.value(prefix + "CATACT_ACT");
            factors.ring_expansion_activity = snapshot.value(prefix + "RINGEXP_ACT");
            factors.activity_distribution = snapshot.value(prefix + "ACT_DISTN_" + node);
            for (const auto* reaction : reactions) {
                const auto key = upper(reaction->name);
                state.five_membered_mole_fraction = partial_pressure_Pa(snapshot, prefix + "P_" + reaction->reactants[0].species + "_" + node) / state.pressure_Pa;
                state.six_membered_mole_fraction = partial_pressure_Pa(snapshot, prefix + "P_" + reaction->product_groups[0][0].species + "_" + node) / state.pressure_Pa;
                const double observed = snapshot.value(prefix + "RATE_" + key + "_" + node);
                ++summary.candidates;
                report << bed << '\t' << node << '\t' << key << '\t' << state.temperature_K << '\t' << state.pressure_Pa
                       << '\t' << state.five_membered_mole_fraction << '\t' << state.six_membered_mole_fraction;
                const auto reason = invalid_composition(state);
                if (!reason.empty()) {
                    ++summary.excluded_invalid_states;
                    ++summary.exclusions_by_reaction.at(key);
                    report << "\tnot_evaluated\t" << observed << "\tNA\tNA\tNA\tNA\tNA\texcluded_invalid_state:" << reason << '\n';
                    continue;
                }
                const ArrheniusParameters arrhenius{snapshot.value(prefix + "LN_A_" + key), 1000 * snapshot.value(prefix + "EA_OVER_R_" + key)};
                EquilibriumParameters equilibrium;
                equilibrium.factor_percent = snapshot.value(prefix + "KREV_FACT_" + key);
                for (std::size_t i = 0; i < 4; ++i) equilibrium.lnK_coefficients[i] = snapshot.value(prefix + "KREV_COEF_" + std::to_string(i + 1) + "_" + key);
                const auto rate = user3_zero_adsorption_rate(arrhenius, equilibrium, state, factors);
                const double absolute = std::abs(rate.net_kmol_m3_bed_s - observed);
                const double net_relative = absolute / std::max({std::abs(rate.net_kmol_m3_bed_s), std::abs(observed), 1e-300});
                const double gross_relative = absolute / std::max(rate.gross_kmol_m3_bed_s, 1e-300);
                const bool mismatch = absolute > absolute_tolerance && gross_relative > gross_relative_tolerance;
                ++summary.checks;
                ++summary.checks_by_reaction.at(key);
                summary.negative_reference_rates += observed < 0 ? 1 : 0;
                summary.mismatches += mismatch ? 1 : 0;
                summary.mismatches_by_reaction.at(key) += mismatch ? 1 : 0;
                summary.max_absolute_error = std::max(summary.max_absolute_error, absolute);
                summary.max_net_relative_error = std::max(summary.max_net_relative_error, net_relative);
                summary.max_gross_relative_error = std::max(summary.max_gross_relative_error, gross_relative);
                report << '\t' << rate.net_kmol_m3_bed_s << '\t' << observed << '\t' << rate.forward_kmol_m3_bed_s
                       << '\t' << rate.reverse_kmol_m3_bed_s << '\t' << absolute << '\t' << net_relative
                       << '\t' << gross_relative << '\t' << (mismatch ? "difference" : "within_tolerance") << '\n';
            }
        }
    }
    report << "\nSUMMARY\nReversible USER3 reactions: " << summary.reactions
           << "\nCandidate comparisons: " << summary.candidates
           << "\nUSER3 rate checks: " << summary.checks
           << "\nExcluded invalid states (not validated): " << summary.excluded_invalid_states
           << "\nNegative HYSYS net rates retained among evaluated states: " << summary.negative_reference_rates
           << "\nDifferences exceeding combined tolerances: " << summary.mismatches
           << "\nMax absolute error: " << summary.max_absolute_error
           << "\nMax net relative error: " << summary.max_net_relative_error
           << "\nMax gross relative error: " << summary.max_gross_relative_error
           << "\nMax exported inverse-adsorption residual from 1: " << summary.max_exported_inverse_adsorption_residual
           << "\n\nReaction\tEvaluated\tExcluded_invalid\tDifferences\n";
    for (const auto& [name, count] : summary.checks_by_reaction) {
        report << name << '\t' << count << '\t' << summary.exclusions_by_reaction.at(name) << '\t' << summary.mismatches_by_reaction.at(name) << '\n';
    }
    if (!report) throw std::runtime_error("Failed to write USER3 audit.");
    return summary;
}

} // namespace ccr

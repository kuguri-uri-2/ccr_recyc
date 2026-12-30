#include "user4_audit.hpp"
#include "model/user4.hpp"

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

struct DehydrogenationReaction {
    const Reaction* source;
    std::string naphthene;
    std::string aromatic;
};

DehydrogenationReaction classify(const Reaction& reaction) {
    const auto invalid = [&] { return std::runtime_error("Unsupported USER4 stoichiometry: " + reaction.name); };
    if (!reaction.reversible || reaction.kind != ReactionKind::simple || reaction.reactants.size() != 1 ||
        reaction.product_groups.size() != 1 || reaction.product_groups[0].size() != 2 ||
        reaction.reactants[0].coefficient != 1) throw invalid();
    const std::string naphthene = reaction.reactants[0].species;
    const auto left = upper(naphthene);
    std::smatch match;
    if (!std::regex_match(left, match, std::regex(R"((6N(6|7|8|9|10|11)|N(12|13|14)))"))) throw invalid();
    const std::string carbon = match[2].matched ? match[2].str() : match[3].str();
    std::string aromatic;
    bool hydrogen = false;
    for (const auto& term : reaction.product_groups[0]) {
        if (upper(term.species) == "H2") {
            if (term.coefficient != 3) throw invalid();
            hydrogen = true;
        } else {
            if (term.coefficient != 1 || upper(term.species) != "A" + carbon) throw invalid();
            aromatic = term.species;
        }
    }
    if (!hydrogen || aromatic.empty()) throw invalid();
    return {&reaction, naphthene, aromatic};
}

double partial_pressure_Pa(const Snapshot& snapshot, const std::string& name) {
    const auto& variable = snapshot.variables.at(name);
    // Untyped P_* uses the mechanism's checked Pa declaration. Negative source
    // values are retained for diagnostics and never clipped into a valid state.
    if (variable.units.empty() || variable.units == "*" || snapshot.format == "validated_binary_OOMF_internal_units") return variable.value;
    return snapshot.pressure_Pa(name);
}

std::string invalid_composition(const User4State& state) {
    if (!std::isfinite(state.naphthene_mole_fraction) || !std::isfinite(state.aromatic_mole_fraction) ||
        !std::isfinite(state.hydrogen_mole_fraction)) return "nonfinite_fraction";
    if (state.naphthene_mole_fraction < 0 || state.aromatic_mole_fraction < 0 || state.hydrogen_mole_fraction < 0) return "negative_fraction";
    if (state.naphthene_mole_fraction + state.aromatic_mole_fraction + state.hydrogen_mole_fraction > 1 + 1e-12) return "fractions_exceed_unity";
    return {};
}

} // namespace

User4AuditSummary audit_user4_snapshot(const Network& network, const Snapshot& snapshot, std::ostream& report) {
    if (upper(network.driving_force_unit) != "PA" || upper(network.rate_constant_time_scale) != "H") {
        throw std::runtime_error("USER4 requires the verified Pa driving-force and hour time-scale declarations.");
    }
    std::vector<DehydrogenationReaction> reactions;
    User4AuditSummary summary;
    for (const auto& reaction : network.reactions) {
        if (reaction.user_class != 4) continue;
        reactions.push_back(classify(reaction));
        const auto key = upper(reaction.name);
        summary.checks_by_reaction[key] = 0;
        summary.exclusions_by_reaction[key] = 0;
        summary.mismatches_by_reaction[key] = 0;
    }
    if (reactions.empty()) throw std::runtime_error("No USER4 reactions in the mechanism.");
    summary.reactions = reactions.size();
    constexpr double absolute_tolerance = 1e-10, gross_relative_tolerance = 1e-5;
    report << std::setprecision(16)
           << "USER4 DEHYDROGENATION/HYDROGENATION - zero acid and metal adsorption branch\n"
           << "Formula inferred from mechanism declarations and exported profiles; original USER4 body is unavailable.\n"
           << "N <=> A+3H2: scale*k*(yN-yA*yH2^3/Keq); no extra (P/P_REF)^3 in the reverse term.\n"
           << "Predictions use active ln(A), Ea/R, equilibrium coefficients, activities and local state.\n"
           << "No exported KFWD, KEQ or RATE is used to calculate the prediction; RATE is only the comparison target.\n"
           << "Scale includes bulk catalyst density/3600, (P/P_REF)^P_MULT_EXPON_DEH,\n"
           << "GLOBAL_ACTIVITY, CATACT_ACT, METAL_ACT, DEHYDGEN_ACT and ACT_DISTN; no extra ACID_ACT.\n"
           << "Rate basis inferred as kmol/(m3 loaded bed * s). Mole fractions = model partial pressure / total pressure.\n"
           << "All eight ADS_AC_*/ADS_ME_* must equal zero. PP_DEH_FACT=-1; PP_HYD_FACT=-4.\n"
           << "Theoretical inverse adsorption is 1; exported residuals checked separately (1e-6), never used in prediction.\n"
           << "Coverage: all exported spline representations, including shared interval endpoints.\n"
           << "Invalid source compositions are recorded and excluded without clipping or normalization.\n"
           << "Negative net rates represent hydrogenation and are retained. Zero-H2 limit is mathematical, not validated by these profiles.\n"
           << "Numerical comparison: abs error <= " << absolute_tolerance << " OR error/(forward+reverse) <= "
           << gross_relative_tolerance << ". Tolerances are unchanged from USER1/USER2/USER3.\n"
           << "Local rate comparison does not establish reactor outlet accuracy or validity outside these profiles.\n"
           << "Snapshot format: " << snapshot.format << "\nUnits inherited: " << snapshot.inherited_unit_count << '\n';
    if (!snapshot.units_reference.empty()) report << "Units reference: " << snapshot.units_reference << '\n';
    report << "\nBed\tNode\tReaction\tT_K\tP_Pa\ty_N\ty_A\ty_H2\tPredicted_net\tHYSYS_RATE"
           << "\tForward\tReverse\tAbs_error\tNet_rel_error\tGross_rel_error\tStatus\n";

    for (int bed = 1; bed <= 3; ++bed) {
        const std::string prefix = "RXR" + std::to_string(bed) + ".RXR.BLK.";
        for (const auto* key : {"ADS_AC_H2", "ADS_AC_C6M", "ADS_AC_PAR", "ADS_AC_NAP", "ADS_AC_ARO",
                                "ADS_ME_PAR", "ADS_ME_NAP", "ADS_ME_ARO"}) {
            if (snapshot.value(prefix + key) != 0) throw std::runtime_error("Unsupported nonzero adsorption coefficient: " + std::string(key));
        }
        if (snapshot.value(prefix + "PP_DEH_FACT") != -1 || snapshot.value(prefix + "PP_HYD_FACT") != -4) {
            throw std::runtime_error("Unsupported USER4 partial-pressure branch.");
        }
        const double density = snapshot.density_kg_m3(prefix + "PARTICLE_DENSITY");
        const double void_fraction = snapshot.value(prefix + "VOID_FRACTION");
        std::set<std::pair<int, int>> nodes;
        const std::regex pattern("^RXR" + std::to_string(bed) + R"(\.RXR\.BLK\.TEMP_\[([0-9]+)_([0-9]+)\]$)");
        for (const auto& [name, variable] : snapshot.variables) {
            (void)variable;
            std::smatch match;
            if (std::regex_match(name, match, pattern)) nodes.emplace(std::stoi(match[1].str()), std::stoi(match[2].str()));
        }
        if (nodes.empty()) throw std::runtime_error("No spline nodes for USER4 bed " + std::to_string(bed));
        for (const auto& [interval, point] : nodes) {
            const std::string node = "[" + std::to_string(interval) + "_" + std::to_string(point) + "]";
            for (const auto* key : {"INV_P_H2_ADS_AC_", "INV_ADS_ME_"}) {
                const double residual = std::abs(snapshot.value(prefix + key + node) - 1);
                summary.max_exported_inverse_adsorption_residual = std::max(summary.max_exported_inverse_adsorption_residual, residual);
                if (residual > 1e-6) throw std::runtime_error("Exported inverse adsorption is inconsistent with the zero-adsorption branch.");
            }
            User4State state;
            state.temperature_K = snapshot.temperature_K(prefix + "TEMP_" + node);
            state.pressure_Pa = snapshot.pressure_Pa(prefix + "PRES_" + node);
            if (!std::isfinite(state.pressure_Pa) || state.pressure_Pa <= 0) throw std::runtime_error("Invalid USER4 total pressure.");
            state.particle_density_kg_m3 = density;
            state.void_fraction = void_fraction;
            state.hydrogen_mole_fraction = partial_pressure_Pa(snapshot, prefix + "P_H2_" + node) / state.pressure_Pa;
            User4Factors factors;
            factors.reference_pressure_Pa = snapshot.value(prefix + "P_REF");
            factors.pressure_exponent = snapshot.value(prefix + "P_MULT_EXPON_DEH");
            factors.global_activity = snapshot.value(prefix + "GLOBAL_ACTIVITY");
            factors.catalyst_activity = snapshot.value(prefix + "CATACT_ACT");
            factors.metal_activity = snapshot.value(prefix + "METAL_ACT");
            factors.dehydrogenation_activity = snapshot.value(prefix + "DEHYDGEN_ACT");
            factors.activity_distribution = snapshot.value(prefix + "ACT_DISTN_" + node);
            for (const auto& reaction : reactions) {
                const auto key = upper(reaction.source->name);
                state.naphthene_mole_fraction = partial_pressure_Pa(snapshot, prefix + "P_" + reaction.naphthene + "_" + node) / state.pressure_Pa;
                state.aromatic_mole_fraction = partial_pressure_Pa(snapshot, prefix + "P_" + reaction.aromatic + "_" + node) / state.pressure_Pa;
                const double observed = snapshot.value(prefix + "RATE_" + key + "_" + node);
                ++summary.candidates;
                report << bed << '\t' << node << '\t' << key << '\t' << state.temperature_K << '\t' << state.pressure_Pa
                       << '\t' << state.naphthene_mole_fraction << '\t' << state.aromatic_mole_fraction << '\t' << state.hydrogen_mole_fraction;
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
                const auto rate = user4_zero_adsorption_rate(arrhenius, equilibrium, state, factors);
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
    report << "\nSUMMARY\nReversible USER4 reactions: " << summary.reactions
           << "\nCandidate comparisons: " << summary.candidates
           << "\nUSER4 rate checks: " << summary.checks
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
    if (!report) throw std::runtime_error("Failed to write USER4 audit.");
    return summary;
}

} // namespace ccr

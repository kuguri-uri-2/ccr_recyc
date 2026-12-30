#include "user2_audit.hpp"
#include "model/user2.hpp"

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

struct RingReaction {
    const Reaction* source;
    std::string paraffin;
    std::string naphthene;
};

RingReaction classify(const Reaction& reaction) {
    const auto invalid = [&] { return std::runtime_error("Unsupported USER2 stoichiometry: " + reaction.name); };
    if (reaction.kind != ReactionKind::simple || reaction.product_groups.size() != 1) throw invalid();
    const auto& single = reaction.reversible ? reaction.reactants : reaction.product_groups[0];
    const auto& pair = reaction.reversible ? reaction.product_groups[0] : reaction.reactants;
    if (single.size() != 1 || pair.size() != 2 || single[0].coefficient != 1) throw invalid();
    std::string naphthene;
    bool hydrogen = false;
    for (const auto& term : pair) {
        if (term.coefficient != 1) throw invalid();
        if (upper(term.species) == "H2") hydrogen = true;
        else naphthene = term.species;
    }
    if (!hydrogen || !std::regex_match(upper(single[0].species), std::regex(R"((P|NP|IP|SBP|MBP)[0-9]+)")) ||
        !std::regex_match(upper(naphthene), std::regex(R"((5N|6N|N)[0-9]+)"))) throw invalid();
    // The sole supported irreversible source branch has a distinct kinetic order.
    if (!reaction.reversible && (upper(reaction.name) != "NP62RINGC" ||
        upper(single[0].species) != "NP6" || upper(naphthene) != "6N6")) throw invalid();
    return {&reaction, single[0].species, naphthene};
}

double partial_pressure_Pa(const Snapshot& snapshot, const std::string& name) {
    const auto& variable = snapshot.variables.at(name);
    // Preserve negative source values for exclusion diagnostics; the rate API
    // rejects them. Untyped P_* uses the mechanism's checked Pa declaration.
    if (variable.units.empty() || variable.units == "*" || snapshot.format == "validated_binary_OOMF_internal_units") {
        return variable.value;
    }
    return snapshot.pressure_Pa(name);
}

std::string invalid_composition(const User2State& state, bool reversible) {
    if (!std::isfinite(state.paraffin_mole_fraction) || !std::isfinite(state.naphthene_mole_fraction) ||
        !std::isfinite(state.hydrogen_mole_fraction)) return "nonfinite_fraction";
    if (state.paraffin_mole_fraction < 0 || state.naphthene_mole_fraction < 0 || state.hydrogen_mole_fraction < 0) {
        return "negative_fraction";
    }
    if (state.paraffin_mole_fraction + state.naphthene_mole_fraction + state.hydrogen_mole_fraction > 1 + 1e-12) {
        return "fractions_exceed_unity";
    }
    if (!reversible && state.hydrogen_mole_fraction == 0) return "opening_requires_positive_hydrogen";
    return {};
}

} // namespace

User2AuditSummary audit_user2_snapshot(const Network& network, const Snapshot& snapshot, std::ostream& report) {
    if (upper(network.driving_force_unit) != "PA" || upper(network.rate_constant_time_scale) != "H") {
        throw std::runtime_error("USER2 requires the verified Pa driving-force and hour time-scale declarations.");
    }
    std::vector<RingReaction> reactions;
    User2AuditSummary summary;
    for (const auto& reaction : network.reactions) {
        if (reaction.user_class != 2) continue;
        reactions.push_back(classify(reaction));
        if (reaction.reversible) ++summary.reversible_reactions;
        else ++summary.irreversible_reactions;
        summary.checks_by_reaction[upper(reaction.name)] = 0;
        summary.exclusions_by_reaction[upper(reaction.name)] = 0;
    }
    if (reactions.empty()) throw std::runtime_error("No USER2 reactions in the mechanism.");
    // Retain USER1's comparison criterion. Existing USER2 residuals are reported,
    // rather than increasing tolerances until all comparisons pass.
    constexpr double absolute_tolerance = 1e-10, gross_relative_tolerance = 1e-5;
    report << std::setprecision(16)
           << "USER2 RING CLOSURE/OPENING - zero acid and metal adsorption branch\n"
           << "Formula inferred from mechanism declarations and exported profiles; original USER2 body is unavailable.\n"
           << "Predictions use active ln(A), Ea/R, equilibrium coefficients, activities and local state.\n"
           << "No exported KFWD, KEQ or RATE is used to calculate the predicted rate. RATE is only a comparison target.\n"
           << "Closure P <=> N+H2: scale*k*(yP-yN*yH2/Keq).\n"
           << "Irreversible NP62RINGC 6N6+H2 => NP6: scale*k*yN; no extra H2 multiplier or reverse term.\n"
           << "Opening expression is checked only in hydrogen-rich supplied profiles, not at zero hydrogen.\n"
           << "Scale includes bulk catalyst density/3600, (P/P_REF)^P_MULT_EXPON_RIN,\n"
           << "GLOBAL_ACTIVITY, CATACT_ACT, RINGCL_ACT and ACT_DISTN; no extra ACID_ACT/METAL_ACT.\n"
           << "Rate basis inferred as kmol/(m3 loaded bed * s). Mole fractions = model partial pressure / total pressure.\n"
           << "All eight ADS_AC_*/ADS_ME_* must equal zero. PP_RINGCL_FACT=-1; PP_RINGOP_FACT=-2.\n"
           << "Theoretical inverse adsorption is 1; exported residuals are checked separately (1e-6), not used in prediction.\n"
           << "All exported spline representations are considered, including shared interval endpoints.\n"
           << "Invalid source compositions are recorded and excluded without clipping or normalization.\n"
           << "Numerical comparison: abs error <= " << absolute_tolerance
           << " OR error/(forward+reverse) <= " << gross_relative_tolerance << ".\n"
           << "Local rate validation is not a validation of reactor product accuracy.\n"
           << "Snapshot format: " << snapshot.format << "\nUnits inherited: " << snapshot.inherited_unit_count << '\n';
    if (!snapshot.units_reference.empty()) report << "Units reference: " << snapshot.units_reference << '\n';
    report << "\nBed\tNode\tReaction\tT_K\tP_Pa\ty_paraffin\ty_naphthene\ty_H2\tPredicted_net\tHYSYS_RATE"
           << "\tForward\tReverse\tAbs_error\tNet_rel_error\tGross_rel_error\tStatus\n";

    for (int bed = 1; bed <= 3; ++bed) {
        const std::string prefix = "RXR" + std::to_string(bed) + ".RXR.BLK.";
        for (const auto* key : {"ADS_AC_H2", "ADS_AC_C6M", "ADS_AC_PAR", "ADS_AC_NAP", "ADS_AC_ARO",
                                "ADS_ME_PAR", "ADS_ME_NAP", "ADS_ME_ARO"}) {
            if (snapshot.value(prefix + key) != 0) throw std::runtime_error("Unsupported nonzero adsorption coefficient: " + std::string(key));
        }
        if (snapshot.value(prefix + "PP_RINGCL_FACT") != -1 || snapshot.value(prefix + "PP_RINGOP_FACT") != -2) {
            throw std::runtime_error("Unsupported USER2 partial-pressure branch.");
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
        if (nodes.empty()) throw std::runtime_error("No spline nodes for USER2 bed " + std::to_string(bed));
        for (const auto& [interval, point] : nodes) {
            const std::string node = "[" + std::to_string(interval) + "_" + std::to_string(point) + "]";
            for (const auto* key : {"INV_P_H2_ADS_AC_", "INV_ADS_ME_"}) {
                const double residual = std::abs(snapshot.value(prefix + key + node) - 1);
                summary.max_exported_inverse_adsorption_residual = std::max(summary.max_exported_inverse_adsorption_residual, residual);
                if (residual > 1e-6) throw std::runtime_error("Exported inverse adsorption is inconsistent with the zero-adsorption branch.");
            }
            User2State state;
            state.temperature_K = snapshot.temperature_K(prefix + "TEMP_" + node);
            state.pressure_Pa = snapshot.pressure_Pa(prefix + "PRES_" + node);
            if (!std::isfinite(state.pressure_Pa) || state.pressure_Pa <= 0) throw std::runtime_error("Invalid USER2 total pressure.");
            state.particle_density_kg_m3 = density;
            state.void_fraction = void_fraction;
            state.hydrogen_mole_fraction = partial_pressure_Pa(snapshot, prefix + "P_H2_" + node) / state.pressure_Pa;
            User2Factors factors;
            factors.reference_pressure_Pa = snapshot.value(prefix + "P_REF");
            factors.pressure_exponent = snapshot.value(prefix + "P_MULT_EXPON_RIN");
            factors.global_activity = snapshot.value(prefix + "GLOBAL_ACTIVITY");
            factors.catalyst_activity = snapshot.value(prefix + "CATACT_ACT");
            factors.ring_closure_activity = snapshot.value(prefix + "RINGCL_ACT");
            factors.activity_distribution = snapshot.value(prefix + "ACT_DISTN_" + node);
            for (const auto& reaction : reactions) {
                const auto key = upper(reaction.source->name);
                state.paraffin_mole_fraction = partial_pressure_Pa(snapshot, prefix + "P_" + reaction.paraffin + "_" + node) / state.pressure_Pa;
                state.naphthene_mole_fraction = partial_pressure_Pa(snapshot, prefix + "P_" + reaction.naphthene + "_" + node) / state.pressure_Pa;
                const double observed = snapshot.value(prefix + "RATE_" + key + "_" + node);
                ++summary.candidates;
                report << bed << '\t' << node << '\t' << key << '\t' << state.temperature_K << '\t' << state.pressure_Pa
                       << '\t' << state.paraffin_mole_fraction << '\t' << state.naphthene_mole_fraction << '\t' << state.hydrogen_mole_fraction;
                const auto reason = invalid_composition(state, reaction.source->reversible);
                if (!reason.empty()) {
                    ++summary.excluded_invalid_states;
                    ++summary.exclusions_by_reaction.at(key);
                    report << "\tnot_evaluated\t" << observed << "\tNA\tNA\tNA\tNA\tNA\texcluded_invalid_state:" << reason << '\n';
                    continue;
                }
                const ArrheniusParameters arrhenius{snapshot.value(prefix + "LN_A_" + key), 1000 * snapshot.value(prefix + "EA_OVER_R_" + key)};
                User2Rate rate;
                if (reaction.source->reversible) {
                    EquilibriumParameters equilibrium;
                    equilibrium.factor_percent = snapshot.value(prefix + "KREV_FACT_" + key);
                    for (std::size_t i = 0; i < 4; ++i) equilibrium.lnK_coefficients[i] = snapshot.value(prefix + "KREV_COEF_" + std::to_string(i + 1) + "_" + key);
                    rate = user2_zero_adsorption_ring_closure_rate(arrhenius, equilibrium, state, factors);
                } else {
                    rate = user2_zero_adsorption_ring_opening_rate(arrhenius, state, factors);
                    ++summary.irreversible_checks;
                }
                const double absolute = std::abs(rate.net_kmol_m3_bed_s - observed);
                const double net_relative = absolute / std::max({std::abs(rate.net_kmol_m3_bed_s), std::abs(observed), 1e-300});
                const double gross_relative = absolute / std::max(rate.gross_kmol_m3_bed_s, 1e-300);
                const bool mismatch = absolute > absolute_tolerance && gross_relative > gross_relative_tolerance;
                ++summary.checks;
                ++summary.checks_by_reaction.at(key);
                summary.negative_reference_rates += observed < 0 ? 1 : 0;
                summary.mismatches += mismatch ? 1 : 0;
                summary.max_absolute_error = std::max(summary.max_absolute_error, absolute);
                summary.max_net_relative_error = std::max(summary.max_net_relative_error, net_relative);
                summary.max_gross_relative_error = std::max(summary.max_gross_relative_error, gross_relative);
                report << '\t' << rate.net_kmol_m3_bed_s << '\t' << observed << '\t' << rate.forward_kmol_m3_bed_s
                       << '\t' << rate.reverse_kmol_m3_bed_s << '\t' << absolute << '\t' << net_relative
                       << '\t' << gross_relative << '\t' << (mismatch ? "difference" : "within_tolerance") << '\n';
            }
        }
    }
    report << "\nSUMMARY\nReversible USER2 reactions: " << summary.reversible_reactions
           << "\nIrreversible USER2 reactions: " << summary.irreversible_reactions
           << "\nCandidate comparisons: " << summary.candidates
           << "\nUSER2 rate checks: " << summary.checks
           << "\nExcluded invalid states (not validated): " << summary.excluded_invalid_states
           << "\nIrreversible opening checks: " << summary.irreversible_checks
           << "\nNegative HYSYS net rates retained among evaluated states: " << summary.negative_reference_rates
           << "\nDifferences exceeding combined tolerances: " << summary.mismatches
           << "\nMax absolute error: " << summary.max_absolute_error
           << "\nMax net relative error: " << summary.max_net_relative_error
           << "\nMax gross relative error: " << summary.max_gross_relative_error
           << "\nMax exported inverse-adsorption residual from 1: " << summary.max_exported_inverse_adsorption_residual
           << "\n\nReaction\tEvaluated\tExcluded_invalid\n";
    for (const auto& [name, count] : summary.checks_by_reaction) {
        report << name << '\t' << count << '\t' << summary.exclusions_by_reaction.at(name) << '\n';
    }
    if (!report) throw std::runtime_error("Failed to write USER2 audit.");
    return summary;
}

} // namespace ccr

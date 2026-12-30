#include "user1_audit.hpp"
#include "model/user1.hpp"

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

void close_to(double value, double expected, const std::string& name) {
    if (std::abs(value - expected) > 1e-12) throw std::runtime_error("Unsupported USER1 branch: " + name);
}

double partial_pressure_Pa(const Snapshot& snapshot, const std::string& name) {
    const auto& variable = snapshot.variables.at(name);
    // Model-specific P_* variables are untyped in the ASCII export. Their basis is
    // the mechanism's Reaction Driving Force Unit=Pa, checked before this call.
    if (variable.units.empty() || variable.units == "*" || snapshot.format == "validated_binary_OOMF_internal_units") {
        if (variable.value < 0) throw std::runtime_error("Negative USER1 partial pressure: " + name);
        return variable.value;
    }
    return snapshot.pressure_Pa(name);
}

} // namespace

User1AuditSummary audit_user1_snapshot(const Network& network, const Snapshot& snapshot, std::ostream& report) {
    if (upper(network.driving_force_unit) != "PA" || upper(network.rate_constant_time_scale) != "H") {
        throw std::runtime_error("USER1 requires the verified Pa driving-force and hour time-scale declarations.");
    }
    std::vector<const Reaction*> reactions;
    for (const auto& reaction : network.reactions) {
        if (reaction.user_class != 1) continue;
        if (!reaction.reversible || reaction.kind != ReactionKind::simple || reaction.reactants.size() != 1 ||
            reaction.product_groups.size() != 1 || reaction.product_groups[0].size() != 1 ||
            reaction.reactants[0].coefficient != 1 || reaction.product_groups[0][0].coefficient != 1) {
            throw std::runtime_error("Unsupported USER1 stoichiometry: " + reaction.name);
        }
        reactions.push_back(&reaction);
    }
    if (reactions.empty()) throw std::runtime_error("No USER1 reactions in the mechanism.");
    constexpr double absolute_tolerance = 1e-10, gross_relative_tolerance = 1e-5;
    User1AuditSummary summary;
    report << std::setprecision(16)
           << "USER1 ISOMERIZATION - zero acid adsorption branch\n"
           << "Independent rate calculation from active ln(A), Ea/R, equilibrium coefficients and local state.\n"
           << "No exported KFWD, KEQ or RATE is used to calculate the predicted rate.\n"
           << "Exported RATE is read only as the comparison target.\n"
           << "Local mole fractions are obtained from model partial pressures / total pressure.\n"
           << "Rate basis: kmol/(m3 loaded bed * s); catalyst bulk density = particle density*(1-void fraction).\n"
           << "Coverage is all exported spline representations, including shared interval endpoints.\n"
           << "Requires zero ADS_AC_*; theoretical inverse adsorption is 1. Nonzero adsorption is not implemented.\n"
           << "Exported inverse-adsorption residuals are checked separately (absolute tolerance 1e-6), not inserted into the prediction.\n"
           << "PP_ISOM_FACT=-1 is the verified normalized-partial-pressure branch.\n"
           << "Numerical comparison: abs error <= " << absolute_tolerance
           << " OR error/(forward+reverse) <= " << gross_relative_tolerance << ".\n"
           << "These tolerances assess local rate transfer, not overall reactor product accuracy.\n"
           << "Snapshot format: " << snapshot.format << "\nUnits inherited: " << snapshot.inherited_unit_count << "\n";
    if (!snapshot.units_reference.empty()) report << "Units reference: " << snapshot.units_reference << "\n";
    report << "\nBed\tNode\tReaction\tT_K\tP_Pa\tPredicted_net\tHYSYS_RATE\tForward\tReverse\tAbs_error\tNet_rel_error\tGross_rel_error\tStatus\n";

    for (int bed = 1; bed <= 3; ++bed) {
        const std::string prefix = "RXR" + std::to_string(bed) + ".RXR.BLK.";
        for (const auto* key : {"ADS_AC_H2", "ADS_AC_C6M", "ADS_AC_PAR", "ADS_AC_NAP", "ADS_AC_ARO"}) {
            if (snapshot.value(prefix + key) != 0.0) throw std::runtime_error("Unsupported nonzero acid adsorption coefficient: " + std::string(key));
        }
        close_to(snapshot.value(prefix + "PP_ISOM_FACT"), -1, "PP_ISOM_FACT");
        const double density = snapshot.density_kg_m3(prefix + "PARTICLE_DENSITY");
        const double void_fraction = snapshot.value(prefix + "VOID_FRACTION");
        std::set<std::pair<int, int>> nodes;
        const std::regex node_pattern("^" + std::string("RXR") + std::to_string(bed) + R"(\.RXR\.BLK\.TEMP_\[([0-9]+)_([0-9]+)\]$)");
        for (const auto& [name, variable] : snapshot.variables) {
            (void)variable;
            std::smatch match;
            if (std::regex_match(name, match, node_pattern)) nodes.emplace(std::stoi(match[1].str()), std::stoi(match[2].str()));
        }
        if (nodes.empty()) throw std::runtime_error("No spline nodes for USER1 bed " + std::to_string(bed));
        for (const auto& [interval, point] : nodes) {
            const std::string node = "[" + std::to_string(interval) + "_" + std::to_string(point) + "]";
            const double inverse_residual = std::abs(snapshot.value(prefix + "INV_P_H2_ADS_AC_" + node) - 1);
            summary.max_exported_inverse_adsorption_residual = std::max(summary.max_exported_inverse_adsorption_residual, inverse_residual);
            if (inverse_residual > 1e-6) throw std::runtime_error("Exported inverse adsorption is inconsistent with the zero-adsorption branch.");
            User1State state;
            state.temperature_K = snapshot.temperature_K(prefix + "TEMP_" + node);
            state.pressure_Pa = snapshot.pressure_Pa(prefix + "PRES_" + node);
            state.particle_density_kg_m3 = density;
            state.void_fraction = void_fraction;
            User1Factors factors;
            factors.reference_pressure_Pa = snapshot.value(prefix + "P_REF");
            factors.pressure_exponent = snapshot.value(prefix + "P_MULT_EXPON_ISO");
            factors.global_activity = snapshot.value(prefix + "GLOBAL_ACTIVITY");
            factors.catalyst_activity = snapshot.value(prefix + "CATACT_ACT");
            factors.acid_activity = snapshot.value(prefix + "ACID_ACT");
            factors.activity_distribution = snapshot.value(prefix + "ACT_DISTN_" + node);
            for (const auto* reaction : reactions) {
                const auto key = upper(reaction->name);
                std::string family;
                if (key.rfind("MBP", 0) == 0) family = "MBP";
                else if (key.rfind("SBP", 0) == 0) family = "SBP";
                else if (key.rfind("IP", 0) == 0) family = "IP";
                else throw std::runtime_error("Unmapped USER1 activity family: " + key);
                factors.isomer_family_activity = snapshot.value(prefix + family + "ISOM_ACT");
                state.reactant_mole_fraction = partial_pressure_Pa(snapshot, prefix + "P_" + reaction->reactants[0].species + "_" + node) / state.pressure_Pa;
                state.product_mole_fraction = partial_pressure_Pa(snapshot, prefix + "P_" + reaction->product_groups[0][0].species + "_" + node) / state.pressure_Pa;
                const ArrheniusParameters arrhenius{snapshot.value(prefix + "LN_A_" + key), 1000 * snapshot.value(prefix + "EA_OVER_R_" + key)};
                EquilibriumParameters equilibrium;
                equilibrium.factor_percent = snapshot.value(prefix + "KREV_FACT_" + key);
                for (std::size_t i = 0; i < 4; ++i) equilibrium.lnK_coefficients[i] = snapshot.value(prefix + "KREV_COEF_" + std::to_string(i + 1) + "_" + key);
                const auto rate = user1_zero_adsorption_rate(arrhenius, equilibrium, state, factors);
                const double observed = snapshot.value(prefix + "RATE_" + key + "_" + node);
                const double absolute = std::abs(rate.net_kmol_m3_bed_s - observed);
                const double net_relative = absolute / std::max({std::abs(rate.net_kmol_m3_bed_s), std::abs(observed), 1e-300});
                const double gross_relative = absolute / std::max(rate.gross_kmol_m3_bed_s, 1e-300);
                const bool mismatch = absolute > absolute_tolerance && gross_relative > gross_relative_tolerance;
                ++summary.checks;
                summary.negative_reference_rates += observed < 0 ? 1 : 0;
                summary.mismatches += mismatch ? 1 : 0;
                summary.max_absolute_error = std::max(summary.max_absolute_error, absolute);
                summary.max_net_relative_error = std::max(summary.max_net_relative_error, net_relative);
                summary.max_gross_relative_error = std::max(summary.max_gross_relative_error, gross_relative);
                report << bed << '\t' << node << '\t' << key << '\t' << state.temperature_K << '\t' << state.pressure_Pa
                       << '\t' << rate.net_kmol_m3_bed_s << '\t' << observed << '\t' << rate.forward_kmol_m3_bed_s
                       << '\t' << rate.reverse_kmol_m3_bed_s << '\t' << absolute << '\t' << net_relative
                       << '\t' << gross_relative << '\t' << (mismatch ? "difference" : "within_tolerance") << '\n';
            }
        }
    }
    report << "\nSUMMARY\nUSER1 rate checks: " << summary.checks
           << "\nNegative HYSYS net rates retained: " << summary.negative_reference_rates
           << "\nDifferences exceeding combined tolerances: " << summary.mismatches
           << "\nMax absolute error: " << summary.max_absolute_error
           << "\nMax net relative error: " << summary.max_net_relative_error
           << "\nMax gross relative error: " << summary.max_gross_relative_error
           << "\nMax exported inverse-adsorption residual from 1: " << summary.max_exported_inverse_adsorption_residual << "\n";
    if (!report) throw std::runtime_error("Failed to write USER1 audit.");
    return summary;
}

} // namespace ccr

#include "kinetics_audit.hpp"
#include "model/kinetics.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <iomanip>
#include <stdexcept>
#include <string>

namespace ccr {
namespace {

std::string upper(std::string text) {
    std::transform(text.begin(), text.end(), text.begin(), [](unsigned char c) {
        return static_cast<char>(std::toupper(c));
    });
    return text;
}

std::string first_node_name(const Snapshot& snapshot, const std::string& prefix,
                            const std::string& kind, const std::string& reaction) {
    const auto first = prefix + kind + "_" + reaction + "_[1_1]";
    const auto second = prefix + kind + "_" + reaction + "[1_1]";
    const bool has_first = snapshot.variables.count(first) != 0;
    const bool has_second = snapshot.variables.count(second) != 0;
    if (has_first == has_second) throw std::runtime_error("Missing or ambiguous first-node variable for " + kind + " " + reaction);
    return has_first ? first : second;
}

} // namespace

KineticsAuditSummary audit_kinetic_snapshot(const Network& network,
                                           const Snapshot& snapshot, std::ostream& report) {
    constexpr double relative_tolerance = 1e-9, absolute_tolerance = 1e-12;
    KineticsAuditSummary summary;
    double max_abs_forward = 0, max_abs_equilibrium = 0;
    double max_rel_forward = 0, max_rel_equilibrium = 0;
    report << std::setprecision(16)
           << "CCR KINETIC FACTOR CHECK - first spline node of each bed\n"
           << "Snapshot format: " << snapshot.format << "\n"
           << "Snapshot variables: " << snapshot.variables.size() << "\n"
           << "Units inherited from companion snapshot: " << snapshot.inherited_unit_count << "\n";
    if (!snapshot.units_reference.empty()) report << "Units reference: " << snapshot.units_reference << "\n";
    report << "KFWD = exp(ln(A) - (Ea/R in K)/T_K)\n"
           << "Exported EA_OVER_R is multiplied by 1000 to obtain K.\n"
           << "KEQ = exp((c1+c2/T+c3/T^2+c4/T^3)*KREV_FACT/100)\n"
           << "Relative tolerance: " << relative_tolerance << "; absolute tolerance: " << absolute_tolerance << "\n"
           << "The tolerances validate numerical formula transfer, not reactor product accuracy.\n"
           << "No clipping, floors, activity factors or time-unit conversions are applied.\n"
           << "This checks kinetic factors, not the full USER1-USER10 rates or the reactor solution.\n\n"
           << "Kind\tBed\tReaction\tT_K\tCalculated\tExported\tAbs_difference\tRelative_difference\tStatus\n";
    const auto compare = [&](const std::string& kind, int bed, const std::string& reaction,
                             double temperature, double calculated, double exported) {
        if (exported < 0) throw std::runtime_error("Negative exported kinetic factor for " + reaction);
        const double absolute = std::abs(calculated - exported);
        const double relative = absolute / std::max({std::abs(calculated), std::abs(exported), 1e-300});
        std::string status = "match";
        if (relative > relative_tolerance) {
            if (absolute <= absolute_tolerance) { status = "near_zero_difference"; ++summary.near_zero_differences; }
            else { status = "difference"; ++summary.mismatches; }
        }
        if (kind == "KFWD") {
            ++summary.forward_checks;
            max_abs_forward = std::max(max_abs_forward, absolute);
            max_rel_forward = std::max(max_rel_forward, relative);
        } else {
            ++summary.equilibrium_checks;
            max_abs_equilibrium = std::max(max_abs_equilibrium, absolute);
            max_rel_equilibrium = std::max(max_rel_equilibrium, relative);
        }
        report << kind << '\t' << bed << '\t' << reaction << '\t' << temperature << '\t'
               << calculated << '\t' << exported << '\t' << absolute << '\t' << relative << '\t' << status << '\n';
    };
    for (int bed = 1; bed <= 3; ++bed) {
        const std::string prefix = "RXR" + std::to_string(bed) + ".RXR.BLK.";
        const double temperature = snapshot.temperature_K(prefix + "TEMP_[1_1]");
        for (const auto& reaction : network.reactions) {
            const auto key = upper(reaction.name);
            const ArrheniusParameters parameters{snapshot.value(prefix + "LN_A_" + key),
                                                 1000.0 * snapshot.value(prefix + "EA_OVER_R_" + key)};
            const double exported = snapshot.value(first_node_name(snapshot, prefix, "KFWD", key));
            compare("KFWD", bed, reaction.name, temperature, forward_constant(parameters, temperature), exported);
            if (reaction.reversible) {
                EquilibriumParameters equilibrium;
                equilibrium.factor_percent = snapshot.value(prefix + "KREV_FACT_" + key);
                for (std::size_t i = 0; i < equilibrium.lnK_coefficients.size(); ++i) {
                    equilibrium.lnK_coefficients[i] = snapshot.value(prefix + "KREV_COEF_" + std::to_string(i + 1) + "_" + key);
                }
                compare("KEQ", bed, reaction.name, temperature, equilibrium_constant(equilibrium, temperature),
                        snapshot.value(first_node_name(snapshot, prefix, "KEQ", key)));
            }
        }
    }
    report << "\nSUMMARY\nKFWD checks: " << summary.forward_checks
           << "\nKEQ checks: " << summary.equilibrium_checks
           << "\nNear-zero differences retained: " << summary.near_zero_differences
           << "\nDifferences exceeding combined tolerances: " << summary.mismatches
           << "\nMax absolute KFWD difference: " << max_abs_forward
           << "\nMax relative KFWD difference (including tiny values): " << max_rel_forward
           << "\nMax absolute KEQ difference: " << max_abs_equilibrium
           << "\nMax relative KEQ difference: " << max_rel_equilibrium << "\n";
    if (!report) throw std::runtime_error("Failed to write kinetic factor audit.");
    return summary;
}

} // namespace ccr

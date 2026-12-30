#include "model/user3.hpp"
#include "diagnostics/user3_audit.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>

namespace {

void require(bool condition, const std::string& reason) {
    if (!condition) throw std::runtime_error(reason);
}

void near(double actual, double expected, double absolute, const std::string& reason) {
    require(std::abs(actual - expected) <= absolute, reason);
}

template <class F> void rejected(F operation, const std::string& reason) {
    bool failed = false;
    try { operation(); } catch (const std::exception&) { failed = true; }
    require(failed, reason);
}

void independent_math_checks() {
    const ccr::ArrheniusParameters arrhenius{std::log(3600.0), 0};
    const ccr::EquilibriumParameters equilibrium{{std::log(2.0), 0, 0, 0}, 100};
    ccr::User3State state{500, 100000, 0.2, 0.1, 100, 0.5};
    ccr::User3Factors factors;
    factors.reference_pressure_Pa = 100000;
    const auto calculate = [&] { return ccr::user3_zero_adsorption_rate(arrhenius, equilibrium, state, factors); };
    // k=3600, rho_bulk=50: forward=10, reverse=2.5, net=7.5.
    const auto rate = calculate();
    near(rate.forward_kmol_m3_bed_s, 10, 1e-12, "Forward density/time conversion failed.");
    near(rate.reverse_kmol_m3_bed_s, 2.5, 1e-12, "Reverse equilibrium contribution failed.");
    near(rate.net_kmol_m3_bed_s, 7.5, 1e-12, "Independent USER3 rate anchor failed.");
    near(rate.gross_kmol_m3_bed_s, 12.5, 1e-12, "Gross rate scale failed.");
    state.pressure_Pa *= 2;
    near(calculate().net_kmol_m3_bed_s, 7.5 * std::pow(2.0, -0.7), 1e-12, "USER3 pressure exponent or reverse pressure dependence failed.");
    factors.reference_pressure_Pa *= 2;
    near(calculate().net_kmol_m3_bed_s, 7.5, 1e-12, "Pressure ratio is not dimensionless.");
    state.particle_density_kg_m3 = 200;
    state.void_fraction = 0.75;
    near(calculate().net_kmol_m3_bed_s, 7.5, 1e-12, "Bulk density or porosity counted twice.");
    factors.global_activity = 2;
    factors.catalyst_activity = 3;
    factors.ring_expansion_activity = 4;
    factors.activity_distribution = 0.5;
    near(calculate().net_kmol_m3_bed_s, 90, 1e-11, "USER3 activities omitted or applied twice.");
    factors.global_activity = factors.catalyst_activity = factors.ring_expansion_activity = factors.activity_distribution = 1;
    state.five_membered_mole_fraction = 0;
    near(calculate().net_kmol_m3_bed_s, -2.5, 1e-12, "Ring contraction was clipped instead of retained as a negative net rate.");
    state.six_membered_mole_fraction = 0;
    require(calculate().gross_kmol_m3_bed_s == 0, "Absent reactants produced a nonzero rate.");
    state.five_membered_mole_fraction = 0.2;
    near(calculate().net_kmol_m3_bed_s, 10, 1e-12, "Zero-product forward limit failed.");
    state.six_membered_mole_fraction = 0.4;
    near(calculate().net_kmol_m3_bed_s, 0, 1e-12, "USER3 equilibrium limit failed.");
    state.six_membered_mole_fraction = 0.4 * (1 - 1e-10);
    near(calculate().net_kmol_m3_bed_s, 1e-9, 2e-14, "Near-equilibrium signed difference was lost.");
    factors.ring_expansion_activity = 0;
    require(calculate().gross_kmol_m3_bed_s == 0, "Zero ring expansion activity did not stop both directions.");
    factors.ring_expansion_activity = -1;
    rejected(calculate, "Negative ring expansion activity accepted.");
    factors.ring_expansion_activity = 1;
    state.five_membered_mole_fraction = -1e-15;
    rejected(calculate, "Small negative fraction was clipped or accepted.");
    state.five_membered_mole_fraction = 0.8;
    state.six_membered_mole_fraction = 0.8;
    rejected(calculate, "Impossible mole fraction sum accepted.");
    state.five_membered_mole_fraction = 0.2;
    state.six_membered_mole_fraction = -0.1;
    rejected(calculate, "Negative product fraction accepted.");
    state.six_membered_mole_fraction = 0.1;
    state.void_fraction = 1;
    rejected(calculate, "Unit void fraction accepted.");
    state.void_fraction = 0.5;
    state.pressure_Pa = 0;
    rejected(calculate, "Zero pressure accepted.");
    state.pressure_Pa = 100000;
    state.particle_density_kg_m3 = 0;
    rejected(calculate, "Zero catalyst density accepted.");
    state.particle_density_kg_m3 = 100;
    factors.reference_pressure_Pa = -1;
    rejected(calculate, "Negative reference pressure accepted.");
    factors.reference_pressure_Pa = 100000;
    factors.pressure_exponent = std::numeric_limits<double>::quiet_NaN();
    rejected(calculate, "Nonfinite pressure exponent accepted.");
    factors.pressure_exponent = -0.7;
    state.temperature_K = 0;
    rejected(calculate, "Zero kinetic temperature accepted.");
    state.temperature_K = std::numeric_limits<double>::quiet_NaN();
    rejected(calculate, "Nonfinite kinetic temperature accepted.");
}

void regression_checks(const ccr::Network& network, const ccr::Snapshot& snapshot, int wait_C,
                       std::size_t differences, double absolute_cap, double gross_cap, double net_cap) {
    std::ostringstream report;
    const auto result = ccr::audit_user3_snapshot(network, snapshot, report);
    require(result.reactions == 6 && result.candidates == 648 && result.checks == 648,
            "Incomplete 6 reactions x 3 beds x 36 node representations.");
    require(result.excluded_invalid_states == 0, "USER3 source profile unexpectedly contains invalid states.");
    require(result.negative_reference_rates == 0, "Signed USER3 reference coverage changed.");
    require(result.mismatches == differences, "USER3 residual count changed; inspect the differences.");
    require(result.max_absolute_error < absolute_cap && result.max_gross_relative_error < gross_cap && result.max_net_relative_error < net_cap,
            "USER3 error regressed.");
    std::size_t total_differences = 0;
    for (const auto& [name, count] : result.checks_by_reaction) {
        require(count == 108 && result.exclusions_by_reaction.at(name) == 0, "A USER3 reaction lost node coverage.");
        total_differences += result.mismatches_by_reaction.at(name);
    }
    require(total_differences == differences, "Per-reaction difference counts are inconsistent.");
    near(snapshot.density_kg_m3("RXR1.RXR.BLK.PARTICLE_DENSITY"), 560, 1e-9, "Actual snapshot density conversion failed.");
    std::cout << wait_C << " C USER3: " << result.checks << " evaluated, " << differences
              << " known residuals; max abs error " << result.max_absolute_error << ".\n";
}

} // namespace

int main(int argc, char* argv[]) {
    try {
        if (argc != 5) throw std::runtime_error("Expected mechanism and the 510C, 500C, 520C snapshot paths.");
        independent_math_checks();
        const auto network = ccr::load_mechanism(argv[1]);
        const auto baseline = ccr::load_oomf(argv[2]);
        const auto high = ccr::load_oomf(argv[4]);
        const auto low = ccr::load_oomf(argv[3], &high);
        regression_checks(network, baseline, 510, 0, 4e-10, 7e-5, 9e-5);
        regression_checks(network, low, 500, 62, 4e-9, 1.3e-4, 1.3e-4);
        regression_checks(network, high, 520, 0, 3e-11, 5e-6, 5e-6);
        auto changed = baseline;
        changed.variables.at("RXR1.RXR.BLK.ADS_AC_NAP").value = 1e-15;
        rejected([&] { std::ostringstream out; ccr::audit_user3_snapshot(network, changed, out); }, "Small nonzero acid adsorption was ignored.");
        changed.variables.at("RXR1.RXR.BLK.ADS_AC_NAP").value = 0;
        changed.variables.at("RXR1.RXR.BLK.ADS_ME_NAP").value = 1;
        rejected([&] { std::ostringstream out; ccr::audit_user3_snapshot(network, changed, out); }, "Nonzero metal adsorption was ignored.");
        changed.variables.at("RXR1.RXR.BLK.ADS_ME_NAP").value = 0;
        changed.variables.at("RXR1.RXR.BLK.PP_RINGEX_FACT").value = -2;
        rejected([&] { std::ostringstream out; ccr::audit_user3_snapshot(network, changed, out); }, "Unsupported partial-pressure branch was accepted.");
        changed.variables.at("RXR1.RXR.BLK.PP_RINGEX_FACT").value = -1;
        // Neither exported rate factors nor unrelated H2/acid/metal inputs can be required by this zero-adsorption prediction.
        for (auto it = changed.variables.begin(); it != changed.variables.end();) {
            if (it->first.find(".KFWD_") != std::string::npos || it->first.find(".KEQ_") != std::string::npos ||
                it->first.find(".P_H2_[") != std::string::npos || it->first.find(".ACID_ACT") != std::string::npos ||
                it->first.find(".METAL_ACT") != std::string::npos) it = changed.variables.erase(it);
            else ++it;
        }
        std::ostringstream no_factors_report;
        const auto independent = ccr::audit_user3_snapshot(network, changed, no_factors_report);
        require(independent.checks == 648 && independent.mismatches == 0, "Prediction relies on exported factors or unrelated activity multipliers.");
        changed.variables.at("RXR1.RXR.BLK.RATE_N6RINGEX_[1_1]").value += 0.1;
        std::ostringstream changed_report;
        require(ccr::audit_user3_snapshot(network, changed, changed_report).mismatches == 1,
                "Changed reference RATE was copied into the prediction instead of flagged.");
        changed.variables.at("RXR1.RXR.BLK.P_5N6_[1_1]").value = -1e-12;
        std::ostringstream invalid_report;
        const auto invalid = ccr::audit_user3_snapshot(network, changed, invalid_report);
        require(invalid.checks == 647 && invalid.excluded_invalid_states == 1 && invalid.mismatches == 0 &&
                invalid_report.str().find("excluded_invalid_state:negative_fraction") != std::string::npos,
                "Invalid source state was not excluded with its diagnostic.");
        auto wrong = network;
        auto reaction = std::find_if(wrong.reactions.begin(), wrong.reactions.end(), [](const auto& r) { return r.user_class == 3; });
        require(reaction != wrong.reactions.end(), "No USER3 reaction found for guard test.");
        reaction->product_groups[0][0].species = "6N7";
        rejected([&] { std::ostringstream out; ccr::audit_user3_snapshot(wrong, baseline, out); }, "Mismatched carbon numbers accepted as ring expansion.");
        reaction->product_groups[0][0].species = "6N6";
        reaction->reversible = false;
        rejected([&] { std::ostringstream out; ccr::audit_user3_snapshot(wrong, baseline, out); }, "Irreversible mechanism processed as reversible USER3.");
        std::cout << "USER3 analytical examples, equilibrium/sign, domain guards, independent prediction and three-regime regression passed.\n"
                  << "62 source comparisons remain outside unchanged tolerances at 500 C; their errors are retained.\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "Test failure: " << error.what() << '\n';
        return 1;
    }
}

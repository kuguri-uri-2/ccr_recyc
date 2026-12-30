#include "model/user2.hpp"
#include "diagnostics/user2_audit.hpp"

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
    ccr::User2State state{500, 100000, 0.2, 0.1, 0.5, 100, 0.5};
    ccr::User2Factors factors;
    factors.reference_pressure_Pa = 100000;
    const auto closure = [&] { return ccr::user2_zero_adsorption_ring_closure_rate(arrhenius, equilibrium, state, factors); };
    const auto opening = [&] { return ccr::user2_zero_adsorption_ring_opening_rate(arrhenius, state, factors); };
    // k=3600, rho_bulk=50: closure=50*(.2-.1*.5/2), opening=50*.1.
    const auto rate = closure();
    near(rate.forward_kmol_m3_bed_s, 10, 1e-12, "Closure forward/time/density conversion failed.");
    near(rate.reverse_kmol_m3_bed_s, 1.25, 1e-12, "Closure reverse hydrogen/equilibrium factor failed.");
    near(rate.net_kmol_m3_bed_s, 8.75, 1e-12, "Independent closure anchor failed.");
    near(rate.gross_kmol_m3_bed_s, 11.25, 1e-12, "Closure gross rate failed.");
    near(opening().net_kmol_m3_bed_s, 5, 1e-12, "Opening acquired an unwanted hydrogen multiplier.");
    require(opening().reverse_kmol_m3_bed_s == 0, "Irreversible opening acquired a reverse term.");
    state.hydrogen_mole_fraction = 0.1;
    near(opening().net_kmol_m3_bed_s, 5, 1e-12, "Opening incorrectly depends on positive hydrogen fraction.");
    near(closure().reverse_kmol_m3_bed_s, 0.25, 1e-12, "Closure reverse rate must depend on hydrogen.");
    state.hydrogen_mole_fraction = 0;
    near(closure().net_kmol_m3_bed_s, 10, 1e-12, "Zero-hydrogen closure limit failed.");
    rejected(opening, "Opening extrapolated to the unverified zero-hydrogen domain.");
    state.hydrogen_mole_fraction = 0.5;
    state.pressure_Pa *= 2;
    near(closure().net_kmol_m3_bed_s, 8.75 * std::pow(2.0, -0.7), 1e-12,
         "Extra total-pressure factor inserted into closure reverse term.");
    near(opening().net_kmol_m3_bed_s, 5 * std::pow(2.0, -0.7), 1e-12, "Opening pressure exponent failed.");
    factors.reference_pressure_Pa *= 2;
    near(closure().net_kmol_m3_bed_s, 8.75, 1e-12, "Pressure ratio is not dimensionless.");
    state.particle_density_kg_m3 = 200;
    state.void_fraction = 0.75;
    near(closure().net_kmol_m3_bed_s, 8.75, 1e-12, "Bulk density/porosity counted twice.");
    factors.global_activity = 2;
    factors.catalyst_activity = 3;
    factors.ring_closure_activity = 4;
    factors.activity_distribution = 0.5;
    near(closure().net_kmol_m3_bed_s, 105, 1e-11, "Closure activities omitted or applied twice.");
    near(opening().net_kmol_m3_bed_s, 60, 1e-11, "Opening activities omitted or applied twice.");
    factors.global_activity = factors.catalyst_activity = factors.ring_closure_activity = factors.activity_distribution = 1;
    state.paraffin_mole_fraction = 0;
    near(closure().net_kmol_m3_bed_s, -1.25, 1e-12, "Negative net closure rate was clipped.");
    state.paraffin_mole_fraction = 0.025;
    near(closure().net_kmol_m3_bed_s, 0, 1e-14, "Closure equilibrium limit failed.");
    state.paraffin_mole_fraction *= 1 + 1e-10;
    near(closure().net_kmol_m3_bed_s, 1.25e-10, 1e-14, "Near-equilibrium signed difference was lost.");
    factors.ring_closure_activity = 0;
    require(closure().gross_kmol_m3_bed_s == 0 && opening().gross_kmol_m3_bed_s == 0, "Zero activity did not stop reaction.");
    factors.ring_closure_activity = -1;
    rejected(closure, "Negative ring closure activity accepted.");
    factors.ring_closure_activity = 1;
    state.paraffin_mole_fraction = -1e-15;
    rejected(closure, "Small negative source composition was silently clipped.");
    rejected(opening, "Opening accepted negative composition.");
    state.paraffin_mole_fraction = 0.9;
    rejected(closure, "Impossible mole fraction sum accepted.");
    state.paraffin_mole_fraction = 0.2;
    state.void_fraction = 1;
    rejected(closure, "Unit void fraction accepted.");
    state.void_fraction = 0.5;
    state.pressure_Pa = 0;
    rejected(closure, "Zero total pressure accepted.");
    state.pressure_Pa = 100000;
    factors.reference_pressure_Pa = 0;
    rejected(closure, "Zero reference pressure accepted.");
    factors.reference_pressure_Pa = 100000;
    state.particle_density_kg_m3 = -1;
    rejected(closure, "Negative catalyst density accepted.");
    state.particle_density_kg_m3 = 100;
    state.temperature_K = std::numeric_limits<double>::quiet_NaN();
    rejected(closure, "Nonfinite kinetic temperature accepted.");
    rejected([] { ccr::rate_contributions_from_logs(std::numeric_limits<double>::infinity(), 0); }, "Rate overflow was accepted.");
}

void regression_checks(const ccr::Network& network, const ccr::Snapshot& snapshot, int wait_C,
                       std::size_t excluded, std::size_t negative, std::size_t differences,
                       double absolute_cap, double gross_cap) {
    std::ostringstream report;
    const auto result = ccr::audit_user2_snapshot(network, snapshot, report);
    require(result.reversible_reactions == 25 && result.irreversible_reactions == 1, "USER2 direction/class coverage changed.");
    require(result.candidates == 2808, "Incomplete 26 reactions x 3 beds x 36 node representations.");
    require(result.excluded_invalid_states == excluded && result.checks == 2808 - excluded, "Invalid-state exclusions changed.");
    require(result.irreversible_checks == 108, "Irreversible source branch did not cover all nodes.");
    require(result.negative_reference_rates == negative, "Signed reference-rate coverage changed.");
    require(result.mismatches == differences, "USER2 residual count changed; inspect source/prediction differences.");
    require(result.max_absolute_error < absolute_cap, "USER2 absolute error regressed.");
    require(result.max_gross_relative_error < gross_cap, "USER2 gross-scaled error regressed.");
    for (const auto& [name, count] : result.checks_by_reaction) {
        require(count > 0 && count + result.exclusions_by_reaction.at(name) == 108, "A USER2 reaction lost node coverage.");
    }
    require(report.str().find("excluded_invalid_state:negative_fraction") != std::string::npos,
            "Nonphysical source compositions were not retained in the report.");
    std::cout << wait_C << " C USER2: " << result.checks << " evaluated, " << excluded << " invalid source states, "
              << differences << " known residuals; max abs error " << result.max_absolute_error << ".\n";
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
        regression_checks(network, baseline, 510, 69, 193, 4, 2e-10, 2e-4);
        regression_checks(network, low, 500, 65, 196, 6, 3e-10, 5e-4);
        regression_checks(network, high, 520, 106, 187, 0, 3e-12, 3e-5);
        require(baseline.variables.count("RXR1.RXR.BLK.KREV_FACT_NP62RINGC") == 0,
                "Irreversible branch unexpectedly acquired equilibrium coefficients.");
        auto changed = baseline;
        changed.variables.at("RXR1.RXR.BLK.ADS_ME_NAP").value = 1e-15;
        rejected([&] { std::ostringstream out; ccr::audit_user2_snapshot(network, changed, out); }, "Nonzero metal adsorption was ignored.");
        changed.variables.at("RXR1.RXR.BLK.ADS_ME_NAP").value = 0;
        changed.variables.at("RXR1.RXR.BLK.ADS_AC_H2").value = 1;
        rejected([&] { std::ostringstream out; ccr::audit_user2_snapshot(network, changed, out); }, "Nonzero acid adsorption was ignored.");
        changed.variables.at("RXR1.RXR.BLK.ADS_AC_H2").value = 0;
        changed.variables.at("RXR1.RXR.BLK.PP_RINGOP_FACT").value = -1;
        rejected([&] { std::ostringstream out; ccr::audit_user2_snapshot(network, changed, out); }, "Unknown partial-pressure branch was accepted.");
        changed.variables.at("RXR1.RXR.BLK.PP_RINGOP_FACT").value = -2;
        // Removing all exported factors must leave the independent audit intact.
        for (auto it = changed.variables.begin(); it != changed.variables.end();) {
            if (it->first.find(".KFWD_") != std::string::npos || it->first.find(".KEQ_") != std::string::npos) it = changed.variables.erase(it);
            else ++it;
        }
        std::ostringstream no_factors_report;
        require(ccr::audit_user2_snapshot(network, changed, no_factors_report).mismatches == 4,
                "Prediction relies on exported kinetic factors.");
        changed.variables.at("RXR1.RXR.BLK.RATE_NP5RINGC_[1_1]").value += 0.1;
        std::ostringstream changed_report;
        require(ccr::audit_user2_snapshot(network, changed, changed_report).mismatches == 5,
                "Changed target RATE was copied into the prediction instead of flagged.");
        changed.variables.at("RXR1.RXR.BLK.P_P5_[1_1]").value = -1e-12;
        std::ostringstream invalid_report;
        const auto invalid = ccr::audit_user2_snapshot(network, changed, invalid_report);
        require(invalid.checks == 2738 && invalid.excluded_invalid_states == 70 && invalid.mismatches == 4,
                "Negative source state was not excluded explicitly.");
        std::cout << "USER2 analytical examples, direction/order, domain guards, independent prediction and three-regime regression passed.\n"
                  << "Known source residuals/exclusions are retained; full profile validation is incomplete.\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "Test failure: " << error.what() << '\n';
        return 1;
    }
}

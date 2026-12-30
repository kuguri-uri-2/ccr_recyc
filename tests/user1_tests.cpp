#include "model/user1.hpp"
#include "diagnostics/user1_audit.hpp"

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
    ccr::User1State state{500, 100000, 0.2, 0.1, 100, 0.5};
    ccr::User1Factors factors;
    factors.reference_pressure_Pa = 100000;
    const auto calculate = [&] { return ccr::user1_zero_adsorption_rate(arrhenius, equilibrium, state, factors); };
    const auto rate = calculate();
    // k=3600, rho_bulk=50: forward=10, reverse=2.5, net=7.5.
    near(rate.forward_kmol_m3_bed_s, 10, 1e-12, "Forward activity/density/time conversion failed.");
    near(rate.reverse_kmol_m3_bed_s, 2.5, 1e-12, "Reverse equilibrium contribution failed.");
    near(rate.net_kmol_m3_bed_s, 7.5, 1e-12, "Independent USER1 rate anchor failed.");
    near(rate.gross_kmol_m3_bed_s, 12.5, 1e-12, "Gross rate scale failed.");
    state.particle_density_kg_m3 = 200;
    state.void_fraction = 0.75;
    near(calculate().net_kmol_m3_bed_s, 7.5, 1e-12, "Particle/bulk density or porosity counted twice.");
    state.pressure_Pa *= 1000;
    factors.reference_pressure_Pa *= 1000;
    near(calculate().net_kmol_m3_bed_s, 7.5, 1e-12, "Pressure ratio is not dimensionless.");
    factors.global_activity = 2;
    near(calculate().net_kmol_m3_bed_s, 15, 1e-12, "Global activity was omitted or applied twice.");
    factors.global_activity = 1;
    state.reactant_mole_fraction = 0;
    near(calculate().net_kmol_m3_bed_s, -2.5, 1e-12, "Negative net reverse rate was clipped.");
    state.reactant_mole_fraction = 0.2;
    state.product_mole_fraction = 0.4;
    near(calculate().net_kmol_m3_bed_s, 0, 1e-12, "Rate should vanish at equilibrium.");
    state.product_mole_fraction = 0.4 * (1 - 1e-10);
    near(calculate().net_kmol_m3_bed_s, 1e-9, 2e-14, "Near-equilibrium signed difference was lost.");
    factors.acid_activity = 0;
    require(calculate().gross_kmol_m3_bed_s == 0, "Zero activity did not stop both directions.");
    factors.acid_activity = -1;
    rejected(calculate, "Negative activity accepted.");
    factors.acid_activity = 1;
    state.void_fraction = 1;
    rejected(calculate, "Unit void fraction accepted.");
    state.void_fraction = 0.5;
    state.pressure_Pa = 0;
    rejected(calculate, "Zero pressure accepted.");
    state.pressure_Pa = 100000;
    state.reactant_mole_fraction = -0.1;
    rejected(calculate, "Negative mole fraction accepted.");
    state.reactant_mole_fraction = 0.8;
    state.product_mole_fraction = 0.8;
    rejected(calculate, "Impossible pair of mole fractions accepted.");
    state.reactant_mole_fraction = 0.2;
    state.product_mole_fraction = 0.1;
    state.temperature_K = std::numeric_limits<double>::quiet_NaN();
    rejected(calculate, "Nonfinite kinetic temperature accepted.");
}

void unit_checks() {
    std::istringstream text("NAME,VALUE,UNITS\nP,400,KPA\nRHO,.56,GM/CC\n");
    const auto snapshot = ccr::parse_oomf_ascii(text);
    near(snapshot.pressure_Pa("P"), 400000, 1e-9, "ASCII kPa to Pa conversion failed.");
    near(snapshot.density_kg_m3("RHO"), 560, 1e-9, "ASCII g/cm3 to kg/m3 conversion failed.");
    rejected([&] { snapshot.pressure_Pa("RHO"); }, "Density units accepted as pressure.");
    rejected([&] { snapshot.density_kg_m3("P"); }, "Pressure units accepted as density.");
}

void regression_checks(const ccr::Network& network, const ccr::Snapshot& snapshot, int wait_C,
                        std::size_t expected_negative, double absolute_cap) {
    std::ostringstream report;
    const auto result = ccr::audit_user1_snapshot(network, snapshot, report);
    require(result.checks == 972, "Incomplete 9 reaction x 3 bed x 36 spline representation coverage.");
    require(result.mismatches == 0, "USER1 disagreement exceeds combined tolerances.");
    require(result.negative_reference_rates == expected_negative, "Signed reference-rate coverage changed.");
    require(result.max_absolute_error < absolute_cap, "USER1 absolute error regressed.");
    require(result.max_gross_relative_error < 1e-4, "USER1 gross-scaled error regressed.");
    near(snapshot.density_kg_m3("RXR1.RXR.BLK.PARTICLE_DENSITY"), 560, 1e-9,
         "Real snapshot catalyst density conversion failed.");
    std::cout << wait_C << " C USER1: " << result.checks << " checks, " << result.negative_reference_rates
              << " negative reference rates; max abs error " << result.max_absolute_error << ".\n";
}

} // namespace

int main(int argc, char* argv[]) {
    try {
        if (argc != 5) throw std::runtime_error("Expected mechanism and the 510C, 500C, 520C snapshot paths.");
        independent_math_checks();
        unit_checks();
        const auto network = ccr::load_mechanism(argv[1]);
        const auto baseline = ccr::load_oomf(argv[2]);
        const auto high = ccr::load_oomf(argv[4]);
        const auto low = ccr::load_oomf(argv[3], &high);
        regression_checks(network, baseline, 510, 305, 3e-11);
        regression_checks(network, low, 500, 286, 3e-10);
        regression_checks(network, high, 520, 322, 1e-12);
        auto unsupported = baseline;
        unsupported.variables.at("RXR1.RXR.BLK.ADS_AC_H2").value = 1;
        rejected([&] { std::ostringstream out; ccr::audit_user1_snapshot(network, unsupported, out); },
                 "Nonzero adsorption silently processed as the zero-adsorption branch.");
        unsupported.variables.at("RXR1.RXR.BLK.ADS_AC_H2").value = 1e-15;
        rejected([&] { std::ostringstream out; ccr::audit_user1_snapshot(network, unsupported, out); },
                 "A small nonzero adsorption coefficient was silently discarded.");
        auto corrupted_target = baseline;
        corrupted_target.variables.at("RXR1.RXR.BLK.RATE_MBP6ISOM_[1_1]").value += 0.1;
        std::ostringstream changed_report;
        require(ccr::audit_user1_snapshot(network, corrupted_target, changed_report).mismatches == 1,
                "Changed exported RATE was used as the prediction instead of detected as a mismatch.");
        std::cout << "USER1 independent math, unit conversions, sign, domain guards and three-regime checks passed.\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "Test failure: " << error.what() << '\n';
        return 1;
    }
}

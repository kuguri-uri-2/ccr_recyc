#include "model/user4.hpp"
#include "diagnostics/user4_audit.hpp"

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
    ccr::User4State state{500, 100000, 0.2, 0.1, 0.5, 100, 0.5};
    ccr::User4Factors factors;
    factors.reference_pressure_Pa = 100000;
    const auto calculate = [&] { return ccr::user4_zero_adsorption_rate(arrhenius, equilibrium, state, factors); };
    // k=3600, rho_bulk=50: forward=10, reverse=50*.1*.5^3/2=.3125.
    const auto rate = calculate();
    near(rate.forward_kmol_m3_bed_s, 10, 1e-12, "Forward density/time conversion failed.");
    near(rate.reverse_kmol_m3_bed_s, 0.3125, 1e-12, "Hydrogen cubic power or equilibrium factor failed.");
    near(rate.net_kmol_m3_bed_s, 9.6875, 1e-12, "Independent USER4 rate anchor failed.");
    near(rate.gross_kmol_m3_bed_s, 10.3125, 1e-12, "Gross rate scale failed.");
    state.hydrogen_mole_fraction = 0.25;
    near(calculate().reverse_kmol_m3_bed_s, 0.0390625, 1e-12, "Halving H2 should reduce the reverse contribution eightfold.");
    near(calculate().forward_kmol_m3_bed_s, 10, 1e-12, "An unwanted H2 factor entered the forward term.");
    state.hydrogen_mole_fraction = 0;
    near(calculate().net_kmol_m3_bed_s, 10, 1e-12, "Zero-H2 mathematical limit failed.");
    require(calculate().reverse_kmol_m3_bed_s == 0, "Hydrogenation persisted at zero H2.");
    state.hydrogen_mole_fraction = 0.5;
    state.pressure_Pa *= 2;
    near(calculate().net_kmol_m3_bed_s, 9.6875 * std::pow(2.0, 0.02), 1e-12,
         "Pressure exponent is incorrect or extra pressure powers entered the reverse term.");
    factors.reference_pressure_Pa *= 2;
    near(calculate().net_kmol_m3_bed_s, 9.6875, 1e-12, "Pressure ratio is not dimensionless.");
    state.particle_density_kg_m3 = 200;
    state.void_fraction = 0.75;
    near(calculate().net_kmol_m3_bed_s, 9.6875, 1e-12, "Bulk density or porosity counted twice.");
    factors.global_activity = 2;
    factors.catalyst_activity = 3;
    factors.metal_activity = 4;
    factors.dehydrogenation_activity = 5;
    factors.activity_distribution = 0.5;
    near(calculate().net_kmol_m3_bed_s, 581.25, 1e-10, "USER4 activities omitted or applied twice.");
    factors.global_activity = factors.catalyst_activity = factors.metal_activity = factors.dehydrogenation_activity = factors.activity_distribution = 1;
    state.naphthene_mole_fraction = 0;
    near(calculate().net_kmol_m3_bed_s, -0.3125, 1e-12, "Net hydrogenation was clipped instead of retained as a negative rate.");
    state.aromatic_mole_fraction = 0;
    require(calculate().gross_kmol_m3_bed_s == 0, "Absent reactants produced a rate.");
    state.naphthene_mole_fraction = 0.2;
    near(calculate().net_kmol_m3_bed_s, 10, 1e-12, "Zero-aromatic forward limit failed.");
    state.naphthene_mole_fraction = 0.00625;
    state.aromatic_mole_fraction = 0.1;
    near(calculate().net_kmol_m3_bed_s, 0, 1e-14, "USER4 equilibrium limit failed.");
    state.aromatic_mole_fraction *= 1 - 1e-10;
    near(calculate().net_kmol_m3_bed_s, 3.125e-11, 2e-15, "Near-equilibrium signed difference was lost.");
    factors.metal_activity = 0;
    require(calculate().gross_kmol_m3_bed_s == 0, "Zero metal activity did not stop both directions.");
    factors.metal_activity = -1;
    rejected(calculate, "Negative metal activity accepted.");
    factors.metal_activity = 1;
    state.naphthene_mole_fraction = -1e-15;
    rejected(calculate, "Small negative naphthene fraction was clipped or accepted.");
    state.naphthene_mole_fraction = 0.2;
    state.aromatic_mole_fraction = -0.1;
    rejected(calculate, "Negative aromatic fraction accepted.");
    state.aromatic_mole_fraction = 0.1;
    state.hydrogen_mole_fraction = -0.1;
    rejected(calculate, "Negative hydrogen fraction accepted.");
    state.hydrogen_mole_fraction = 0.8;
    rejected(calculate, "Impossible mole fraction sum accepted.");
    state.hydrogen_mole_fraction = 0.5;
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
    factors.pressure_exponent = 0.02;
    state.temperature_K = 0;
    rejected(calculate, "Zero kinetic temperature accepted.");
    state.temperature_K = std::numeric_limits<double>::quiet_NaN();
    rejected(calculate, "Nonfinite kinetic temperature accepted.");
}

void regression_checks(const ccr::Network& network, const ccr::Snapshot& snapshot, int wait_C,
                       std::size_t excluded, std::size_t negative, std::size_t differences,
                       double absolute_cap, double gross_cap, double net_cap) {
    std::ostringstream report;
    const auto result = ccr::audit_user4_snapshot(network, snapshot, report);
    require(result.reactions == 9 && result.candidates == 972, "Incomplete 9 reactions x 3 beds x 36 node representations.");
    require(result.checks == 972 - excluded && result.excluded_invalid_states == excluded, "USER4 invalid-state coverage changed.");
    require(result.negative_reference_rates == negative, "Signed USER4 reference coverage changed.");
    require(result.mismatches == differences, "USER4 residual count changed; inspect the differences.");
    require(result.max_absolute_error < absolute_cap && result.max_gross_relative_error < gross_cap && result.max_net_relative_error < net_cap,
            "USER4 error regressed.");
    std::size_t total_differences = 0;
    for (const auto& [name, count] : result.checks_by_reaction) {
        require(count > 0 && count + result.exclusions_by_reaction.at(name) == 108, "A USER4 reaction lost node coverage.");
        total_differences += result.mismatches_by_reaction.at(name);
    }
    require(total_differences == differences, "Per-reaction difference counts are inconsistent.");
    require(report.str().find("excluded_invalid_state:negative_fraction") != std::string::npos,
            "Nonphysical source compositions were not retained in the report.");
    near(snapshot.density_kg_m3("RXR1.RXR.BLK.PARTICLE_DENSITY"), 560, 1e-9, "Actual snapshot density conversion failed.");
    std::cout << wait_C << " C USER4: " << result.checks << " evaluated, " << excluded << " invalid source states, "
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
        regression_checks(network, baseline, 510, 65, 40, 4, 5e-8, 2e-4, 2e-4);
        regression_checks(network, low, 500, 60, 30, 282, 8e-8, 8e-4, 0.017);
        regression_checks(network, high, 520, 100, 29, 0, 8e-11, 2e-5, 1.5e-5);
        auto changed = baseline;
        changed.variables.at("RXR1.RXR.BLK.ADS_AC_NAP").value = 1e-15;
        rejected([&] { std::ostringstream out; ccr::audit_user4_snapshot(network, changed, out); }, "Small nonzero acid adsorption was ignored.");
        changed.variables.at("RXR1.RXR.BLK.ADS_AC_NAP").value = 0;
        changed.variables.at("RXR1.RXR.BLK.ADS_ME_ARO").value = 1;
        rejected([&] { std::ostringstream out; ccr::audit_user4_snapshot(network, changed, out); }, "Nonzero metal adsorption was ignored.");
        changed.variables.at("RXR1.RXR.BLK.ADS_ME_ARO").value = 0;
        changed.variables.at("RXR1.RXR.BLK.PP_DEH_FACT").value = -2;
        rejected([&] { std::ostringstream out; ccr::audit_user4_snapshot(network, changed, out); }, "Unsupported forward pressure branch was accepted.");
        changed.variables.at("RXR1.RXR.BLK.PP_DEH_FACT").value = -1;
        changed.variables.at("RXR1.RXR.BLK.PP_HYD_FACT").value = -3;
        rejected([&] { std::ostringstream out; ccr::audit_user4_snapshot(network, changed, out); }, "Unsupported reverse pressure branch was accepted.");
        changed.variables.at("RXR1.RXR.BLK.PP_HYD_FACT").value = -4;
        for (auto it = changed.variables.begin(); it != changed.variables.end();) {
            if (it->first.find(".KFWD_") != std::string::npos || it->first.find(".KEQ_") != std::string::npos ||
                it->first.find(".ACID_ACT") != std::string::npos) it = changed.variables.erase(it);
            else ++it;
        }
        std::ostringstream no_factors_report;
        require(ccr::audit_user4_snapshot(network, changed, no_factors_report).mismatches == 4,
                "Prediction relies on exported factors or an extra acid activity multiplier.");
        changed.variables.at("RXR1.RXR.BLK.RATE_6NDEHYDROG_[1_1]").value += 0.1;
        std::ostringstream changed_report;
        require(ccr::audit_user4_snapshot(network, changed, changed_report).mismatches == 5,
                "Changed reference RATE was copied into the prediction instead of flagged.");
        changed.variables.at("RXR1.RXR.BLK.P_6N6_[1_1]").value = -1e-12;
        std::ostringstream invalid_report;
        const auto invalid = ccr::audit_user4_snapshot(network, changed, invalid_report);
        require(invalid.checks == 906 && invalid.excluded_invalid_states == 66 && invalid.mismatches == 4 &&
                invalid_report.str().find("excluded_invalid_state:negative_fraction") != std::string::npos,
                "Invalid source state was not excluded with its diagnostic.");
        auto wrong = network;
        auto reaction = std::find_if(wrong.reactions.begin(), wrong.reactions.end(), [](const auto& r) { return r.user_class == 4; });
        require(reaction != wrong.reactions.end(), "No USER4 reaction found for guard test.");
        auto hydrogen = std::find_if(reaction->product_groups[0].begin(), reaction->product_groups[0].end(), [](const auto& t) { return t.species == "H2"; });
        require(hydrogen != reaction->product_groups[0].end(), "No H2 found for stoichiometry guard test.");
        hydrogen->coefficient = 2;
        rejected([&] { std::ostringstream out; ccr::audit_user4_snapshot(wrong, baseline, out); }, "Incorrect hydrogen stoichiometry was accepted.");
        hydrogen->coefficient = 3;
        reaction->product_groups[0][0].species = "A7";
        rejected([&] { std::ostringstream out; ccr::audit_user4_snapshot(wrong, baseline, out); }, "Mismatched carbon numbers were accepted.");
        reaction->product_groups[0][0].species = "A6";
        reaction->reversible = false;
        rejected([&] { std::ostringstream out; ccr::audit_user4_snapshot(wrong, baseline, out); }, "Irreversible mechanism processed as reversible USER4.");
        std::cout << "USER4 analytical examples, cubic H2 order, equilibrium/sign, guards and three-regime regression passed.\n"
                  << "286 comparisons remain outside unchanged tolerances; 225 invalid source states are not validated.\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "Test failure: " << error.what() << '\n';
        return 1;
    }
}

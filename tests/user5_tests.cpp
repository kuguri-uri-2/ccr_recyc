#include "model/products.hpp"
#include "model/user5.hpp"
#include "diagnostics/user5_audit.hpp"

#include <cmath>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>

namespace {

void require(bool ok, const std::string& reason) { if (!ok) throw std::runtime_error(reason); }
void near(double actual, double expected, double tolerance, const std::string& reason) { require(std::abs(actual - expected) <= tolerance, reason); }
template<class F> void rejected(F f, const std::string& reason) {
    bool failed = false;
    try { f(); } catch (const std::exception&) { failed = true; }
    require(failed, reason);
}

void mathematical_checks() {
    const ccr::ArrheniusParameters parameters{std::log(3600.0), 0};
    ccr::User5State state{500, 100000, 0.2, 0.5, 100, 0.5};
    ccr::User5Factors factors;
    factors.reference_pressure_Pa = 100000;
    const auto calculate = [&] { return ccr::user5_zero_adsorption_rate(parameters, state, factors); };
    near(calculate().net_kmol_m3_bed_s, 5, 1e-12, "Independent k=3600, rho_bulk=50, yHC=.2, yH2=.5 rate anchor failed.");
    require(calculate().reverse_kmol_m3_bed_s == 0, "Irreversible USER5 acquired a reverse term.");
    state.hydrogen_mole_fraction = 0.25;
    near(calculate().net_kmol_m3_bed_s, 2.5, 1e-12, "USER5 hydrogen order is not one.");
    state.hydrogen_mole_fraction = 0;
    require(calculate().net_kmol_m3_bed_s == 0, "Zero-H2 mathematical limit failed.");
    state.hydrogen_mole_fraction = 0.5;
    state.pressure_Pa *= 2;
    near(calculate().net_kmol_m3_bed_s, 5 * std::pow(2.0, 0.433), 1e-12, "Incorrect pressure dependence.");
    factors.reference_pressure_Pa *= 2;
    near(calculate().net_kmol_m3_bed_s, 5, 1e-12, "Pressure ratio is not dimensionless.");
    state.particle_density_kg_m3 = 200;
    state.void_fraction = 0.75;
    near(calculate().net_kmol_m3_bed_s, 5, 1e-12, "Bulk density/porosity counted twice.");
    factors.global_activity = 2; factors.catalyst_activity = 3; factors.metal_activity = 4;
    factors.pathway_activity = 5; factors.activity_distribution = 0.5;
    near(calculate().net_kmol_m3_bed_s, 300, 1e-10, "Activity scaling failed.");
    factors.pathway_activity = 0;
    require(calculate().net_kmol_m3_bed_s == 0, "Zero pathway activity did not stop reaction.");
    factors.pathway_activity = -1;
    rejected(calculate, "Negative activity accepted.");
    factors.pathway_activity = 1;
    state.hydrocarbon_mole_fraction = -1e-15;
    rejected(calculate, "A negative stream fraction was clipped or accepted.");
    state.hydrocarbon_mole_fraction = 0.7;
    rejected(calculate, "Impossible fraction sum accepted.");
    state.hydrocarbon_mole_fraction = 0.2;
    state.hydrogen_mole_fraction = -0.1;
    rejected(calculate, "Negative H2 fraction accepted.");
    state.hydrogen_mole_fraction = 0.5;
    state.pressure_Pa = 0;
    rejected(calculate, "Zero pressure accepted.");
    state.pressure_Pa = 100000;
    state.void_fraction = 1;
    rejected(calculate, "Unit void fraction accepted.");
    state.void_fraction = 0.5;
    state.temperature_K = std::numeric_limits<double>::quiet_NaN();
    rejected(calculate, "Nonfinite temperature accepted.");
}

void product_checks() {
    ccr::Reaction reaction;
    reaction.kind = ccr::ReactionKind::product_groups;
    reaction.reactants = {{"NP6", 1}, {"H2", 1}};
    reaction.product_groups = {{{"P5", 1}, {"P1", 1}}, {{"P4", 1}, {"P2", 1}}, {{"P3", 2}}};
    const std::vector<double> weights{0.2, 0.3, 0.5};
    const auto coefficients = ccr::product_coefficients(reaction, weights);
    near(coefficients.at("P3"), 1, 1e-15, "P3+P3 multiplicity was lost.");
    const auto source = ccr::component_source_terms(reaction, weights, 10);
    near(source.at("NP6"), -10, 1e-14, "Hydrocarbon consumption counted per alternative.");
    near(source.at("H2"), -10, 1e-14, "Hydrogen consumption counted per alternative.");
    near(source.at("P5"), 2, 1e-14, "First channel source failed.");
    near(source.at("P2"), 3, 1e-14, "Second channel source failed.");
    near(source.at("P3"), 10, 1e-14, "Symmetric channel source failed.");
    const double carbon = 6*source.at("NP6") + source.at("P1") + 2*source.at("P2") + 3*source.at("P3") + 4*source.at("P4") + 5*source.at("P5");
    const double hydrogen = 14*source.at("NP6") + 2*source.at("H2") + 4*source.at("P1") + 6*source.at("P2") + 8*source.at("P3") + 10*source.at("P4") + 12*source.at("P5");
    near(carbon, 0, 1e-12, "Weighted carbon balance failed.");
    near(hydrogen, 0, 1e-12, "Weighted hydrogen balance failed.");
    rejected([&] { ccr::product_coefficients(reaction, {0.2, 0.3, 0.4}); }, "Unnormalized physical weights accepted.");
    rejected([&] { ccr::product_coefficients(reaction, {-1e-15, 0.5, 0.5+1e-15}); }, "Strict physical API silently clipped negative weights.");
    rejected([&] { ccr::product_coefficients(reaction, {1}); }, "Wrong number of channels accepted.");
    rejected([&] { ccr::component_source_terms(reaction, weights, -1e-20); }, "Negative irreversible source rate accepted.");
    reaction.reversible = true;
    rejected([&] { ccr::product_coefficients(reaction, weights); }, "Reversible reaction silently handled as irreversible.");
    reaction.reversible = false;
    reaction.kind = ccr::ReactionKind::simple;
    reaction.reactants = {{"5N6", 1}, {"H2", 1}};
    reaction.product_groups = {{{"5N5", 1}, {"P1", 1}}};
    near(ccr::component_source_terms(reaction, {1}, 2).at("P1"), 2, 1e-14, "Simple reaction source failed.");
    const std::vector<double> raw{0.4, 0.6, -5e-17};
    const auto imported = ccr::import_selectivity_roundoff(raw);
    require(raw[2] < 0 && imported.fractions[2] == 0 && imported.negative_roundoff_values == 1 && imported.max_absolute_change > 0,
            "Explicit roundoff import lost its diagnostic or altered the original input.");
    near(imported.fractions[0] + imported.fractions[1], 1, 1e-15, "Roundoff import did not conserve total selectivity.");
    rejected([] { ccr::import_selectivity_roundoff({-1e-6, 0.5, 0.500001}); }, "Large negative selectivity accepted as roundoff.");
    rejected([] { ccr::import_selectivity_roundoff({0.6, 0.6}); }, "Large sum error accepted as roundoff.");
}

double first_prediction(const std::string& report, const std::string& reaction) {
    const std::string prefix = "1\t[1_1]\t" + reaction + "\t";
    const auto start = report.find(prefix);
    require(start != std::string::npos, "Missing first-node row in report.");
    std::istringstream row(report.substr(start, report.find('\n', start) - start));
    std::string value;
    for (int i = 0; i <= 7; ++i) require(static_cast<bool>(std::getline(row, value, '\t')), "Incomplete rate row.");
    return std::stod(value);
}

void regression(const ccr::Network& network, const ccr::Snapshot& snapshot, int temperature, std::size_t negative, double cap, double gross_cap) {
    std::ostringstream report;
    const auto result = ccr::audit_user5_snapshot(network, snapshot, report);
    require(result.reactions == 26 && result.grouped_reactions == 24 && result.simple_reactions == 2 && result.balanced_channels == 94,
            "USER5 channel coverage changed.");
    require(result.candidates == 2808 && result.checks == 2808 && result.source_term_evaluations == 2808 && result.excluded_invalid_states == 0,
            "Incomplete USER5 node or source-term coverage.");
    require(result.mismatches == 0 && result.max_absolute_error < cap && result.max_gross_relative_error < gross_cap,
            "USER5 rate errors regressed.");
    require(result.negative_reference_rates == negative, "Negative RATE diagnostics changed.");
    require(result.product_coefficient_checks == 528 && result.product_coefficient_mismatches == 0 && result.max_product_coefficient_error <= 1e-12,
            "CPC aggregation disagrees with source.");
    require(result.selectivity_parameter_values == 276 && result.negative_selectivity_roundoff_values == 18 && result.max_selectivity_import_change <= 1e-12,
            "Selectivity roundoff import coverage changed.");
    for (const auto& [name, count] : result.checks_by_reaction) { (void)name; require(count == 108, "A USER5 reaction lost nodes."); }
    std::cout << temperature << " C USER5: " << result.checks << " rates, " << result.product_coefficient_checks << " CPC checks; "
              << negative << " negative reference traces retained; max abs rate error " << result.max_absolute_error << ".\n";
}

} // namespace

int main(int argc, char* argv[]) {
    try {
        if (argc != 5) throw std::runtime_error("Expected mechanism and 510C/500C/520C snapshots.");
        mathematical_checks(); product_checks();
        const auto network = ccr::load_mechanism(argv[1]);
        const auto baseline = ccr::load_oomf(argv[2]);
        const auto high = ccr::load_oomf(argv[4]);
        const auto low = ccr::load_oomf(argv[3], &high);
        regression(network, baseline, 510, 2, 3e-14, 40);
        regression(network, low, 500, 26, 1e-13, 140);
        regression(network, high, 520, 1, 2e-16, 2);
        auto changed = baseline;
        changed.variables.at("RXR1.RXR.BLK.ADS_ME_PAR").value = 1e-15;
        rejected([&] { std::ostringstream out; ccr::audit_user5_snapshot(network, changed, out); }, "Small nonzero adsorption ignored.");
        changed.variables.at("RXR1.RXR.BLK.ADS_ME_PAR").value = 0;
        changed.variables.at("RXR1.RXR.BLK.PP_HG_FACT").value = -1;
        rejected([&] { std::ostringstream out; ccr::audit_user5_snapshot(network, changed, out); }, "Unknown pressure branch accepted.");
        changed.variables.at("RXR1.RXR.BLK.PP_HG_FACT").value = -2;
        for (auto it = changed.variables.begin(); it != changed.variables.end();) {
            if (it->first.find(".KFWD_") != std::string::npos || it->first.find(".KEQ_") != std::string::npos || it->first.find(".ACID_ACT") != std::string::npos) it = changed.variables.erase(it);
            else ++it;
        }
        std::ostringstream independent;
        require(ccr::audit_user5_snapshot(network, changed, independent).mismatches == 0, "Rate prediction relies on exported factors or acid activity.");
        changed.variables.at("RXR1.RXR.BLK.HYDGENOLDE_ACT").value = 2;
        std::ostringstream family;
        ccr::audit_user5_snapshot(network, changed, family);
        near(first_prediction(family.str(), "5N7HYDROGDE"), 2*first_prediction(independent.str(), "5N7HYDROGDE"), 1e-20, "Hydrogde activity family mapping failed.");
        near(first_prediction(family.str(), "MBP6HYDGENOL"), first_prediction(independent.str(), "MBP6HYDGENOL"), 1e-25, "Hydgenol used the Hydrogde activity.");
        changed.variables.at("RXR1.RXR.BLK.HYDGENOLDE_ACT").value = 1;
        const auto group1 = changed.variables.at("RXR1.RXR.BLK.MBP6HYDGENOL_PGRP_1").value;
        const auto group2 = changed.variables.at("RXR1.RXR.BLK.MBP6HYDGENOL_PGRP_2").value;
        changed.variables.at("RXR1.RXR.BLK.MBP6HYDGENOL_PGRP_1").value = group1 + 0.01;
        changed.variables.at("RXR1.RXR.BLK.MBP6HYDGENOL_PGRP_2").value = group2 - 0.01;
        std::ostringstream selectivity_changed;
        const auto selectivity_result = ccr::audit_user5_snapshot(network, changed, selectivity_changed);
        require(selectivity_result.product_coefficient_mismatches == 4 && selectivity_result.mismatches == 0,
                "Changed selectivity did not affect exactly four coefficients in its own bed, or changed total rates.");
        near(first_prediction(selectivity_changed.str(), "MBP6HYDGENOL"), first_prediction(independent.str(), "MBP6HYDGENOL"), 1e-25,
             "Selectivity parameters changed the total kinetic rate.");
        changed.variables.at("RXR1.RXR.BLK.MBP6HYDGENOL_PGRP_1").value = group1;
        changed.variables.at("RXR1.RXR.BLK.MBP6HYDGENOL_PGRP_2").value = group2;
        const std::string rate_key = "RXR1.RXR.BLK.RATE_MBP6HYDGENOL[1_1]";
        changed.variables.emplace("RXR1.RXR.BLK.RATE_MBP6HYDGENOL_[1_1]", changed.variables.at(rate_key));
        rejected([&] { std::ostringstream out; ccr::audit_user5_snapshot(network, changed, out); }, "Ambiguous RATE spelling accepted.");
        changed.variables.erase("RXR1.RXR.BLK.RATE_MBP6HYDGENOL_[1_1]");
        changed.variables.at(rate_key).value += 0.1;
        std::ostringstream altered;
        require(ccr::audit_user5_snapshot(network, changed, altered).mismatches == 1, "Changed target RATE copied into prediction.");
        changed.variables.at(rate_key).value -= 0.1;
        changed.variables.at("RXR1.RXR.BLK.MBP6HYDGENOL_P1_CPC").value += 0.1;
        std::ostringstream altered_cpc;
        require(ccr::audit_user5_snapshot(network, changed, altered_cpc).product_coefficient_mismatches == 1, "CPC target used instead of calculated coefficients.");
        changed.variables.at("RXR1.RXR.BLK.MBP6HYDGENOL_P1_CPC").value -= 0.1;
        changed.variables.at("RXR1.RXR.BLK.P_NP6_[1_1]").value = -1e-12;
        std::ostringstream invalid;
        const auto invalid_result = ccr::audit_user5_snapshot(network, changed, invalid);
        require(invalid_result.checks == 2807 && invalid_result.excluded_invalid_states == 1,
                "Negative stream fraction was corrected using the selectivity policy.");
        auto unbalanced = network;
        for (auto& reaction : unbalanced.reactions) {
            if (reaction.user_class == 5) { reaction.product_groups[0][0].coefficient += 1; break; }
        }
        rejected([&] { std::ostringstream out; ccr::audit_user5_snapshot(unbalanced, baseline, out); }, "Unbalanced source channel accepted.");
        std::cout << "USER5 independent kinetics, alternative channels, C/H balances, roundoff policy and three-regime checks passed.\n";
        return 0;
    } catch (const std::exception& e) { std::cerr << "Test failure: " << e.what() << '\n'; return 1; }
}

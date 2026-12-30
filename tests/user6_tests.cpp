#include "model/products.hpp"
#include "model/user6.hpp"
#include "diagnostics/user6_audit.hpp"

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
    ccr::User6State state{500, 100000, 0.2, 0.5, 100, 0.5};
    ccr::User6Factors factors;
    factors.reference_pressure_Pa = 100000;
    const auto calculate = [&] { return ccr::user6_zero_adsorption_rate(parameters, state, factors); };
    near(calculate().net_kmol_m3_bed_s, 10, 1e-12, "Independent k=3600, rho_bulk=50, yHC=.2 anchor failed.");
    require(calculate().reverse_kmol_m3_bed_s == 0, "Irreversible USER6 acquired a reverse term.");
    state.hydrogen_mole_fraction = 0.25;
    near(calculate().net_kmol_m3_bed_s, 10, 1e-12, "An unwanted H2 multiplier entered the zero-adsorption branch.");
    state.hydrogen_mole_fraction = 0;
    rejected(calculate, "Unverified zero-H2 state was extrapolated.");
    state.hydrogen_mole_fraction = 0.5;
    state.pressure_Pa *= 2;
    near(calculate().net_kmol_m3_bed_s, 10*std::sqrt(2.0), 1e-12, "Incorrect pressure dependence.");
    factors.reference_pressure_Pa *= 2;
    near(calculate().net_kmol_m3_bed_s, 10, 1e-12, "Pressure ratio is not dimensionless.");
    state.particle_density_kg_m3 = 200;
    state.void_fraction = 0.75;
    near(calculate().net_kmol_m3_bed_s, 10, 1e-12, "Bulk density or porosity counted twice.");
    factors.global_activity = 2; factors.catalyst_activity = 3; factors.acid_activity = 4;
    factors.pathway_activity = 5; factors.activity_distribution = 0.5;
    near(calculate().net_kmol_m3_bed_s, 600, 1e-10, "Activity scaling failed.");
    factors.acid_activity = 0;
    require(calculate().net_kmol_m3_bed_s == 0, "Zero acid activity did not stop reaction.");
    factors.acid_activity = -1;
    rejected(calculate, "Negative acid activity accepted.");
    factors.acid_activity = 1;
    state.hydrocarbon_mole_fraction = 0;
    require(calculate().net_kmol_m3_bed_s == 0, "Absent hydrocarbon produced a nonzero rate.");
    state.hydrocarbon_mole_fraction = -1e-15;
    rejected(calculate, "Negative stream fraction clipped or accepted.");
    state.hydrocarbon_mole_fraction = 0.7;
    rejected(calculate, "Impossible mole fraction sum accepted.");
    state.hydrocarbon_mole_fraction = 0.2;
    state.hydrogen_mole_fraction = -0.1;
    rejected(calculate, "Negative H2 fraction accepted.");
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
    factors.pressure_exponent = 0.5;
    state.temperature_K = std::numeric_limits<double>::quiet_NaN();
    rejected(calculate, "Nonfinite temperature accepted.");
}

void hydrodealkylation_balance_check() {
    ccr::Reaction reaction;
    reaction.kind = ccr::ReactionKind::product_groups;
    reaction.reactants = {{"A8", 1}, {"H2", 1}};
    reaction.product_groups = {{{"A7", 1}, {"P1", 1}}, {{"A6", 1}, {"P2", 1}}};
    const auto source = ccr::component_source_terms(reaction, {0.25, 0.75}, 4);
    near(source.at("A8"), -4, 1e-14, "Aromatic consumption counted per alternative.");
    near(source.at("H2"), -4, 1e-14, "H2 stoichiometry was dropped because its kinetic order is zero.");
    near(source.at("A7"), 1, 1e-14, "Aromatic channel 1 failed.");
    near(source.at("A6"), 3, 1e-14, "Aromatic channel 2 failed.");
    near(8*source.at("A8")+7*source.at("A7")+6*source.at("A6")+source.at("P1")+2*source.at("P2"), 0, 1e-12, "Carbon balance failed.");
    near(10*source.at("A8")+8*source.at("A7")+6*source.at("A6")+4*source.at("P1")+6*source.at("P2")+2*source.at("H2"), 0, 1e-12, "Hydrogen balance failed.");
}

double first_prediction(const std::string& report, const std::string& reaction) {
    const std::string prefix = "1\t[1_1]\t" + reaction + "\t";
    const auto start = report.find(prefix);
    require(start != std::string::npos, "Missing first-node report row.");
    std::istringstream row(report.substr(start, report.find('\n', start)-start));
    std::string value;
    for (int i=0; i<=7; ++i) require(static_cast<bool>(std::getline(row, value, '\t')), "Incomplete rate row.");
    return std::stod(value);
}

void regression(const ccr::Network& network, const ccr::Snapshot& snapshot, int temperature,
                std::size_t excluded, std::size_t excluded_p13, std::size_t negative_weights,
                double absolute_cap, double relative_cap) {
    std::ostringstream report;
    const auto result = ccr::audit_user6_snapshot(network, snapshot, report);
    require(result.reactions==27 && result.grouped_reactions==26 && result.simple_reactions==1 && result.balanced_channels==115,
            "USER6 mechanism coverage changed.");
    require(result.candidates==2916 && result.checks==2916-excluded && result.excluded_invalid_states==excluded && result.source_term_evaluations==result.checks,
            "USER6 node/source coverage changed.");
    require(result.mismatches==0 && result.negative_reference_rates==0 && result.max_absolute_error<absolute_cap &&
            result.max_net_relative_error<relative_cap && result.max_gross_relative_error<relative_cap, "USER6 rate comparison regressed.");
    require(result.product_coefficient_checks==654 && result.product_coefficient_mismatches==0 && result.max_product_coefficient_error<=1e-12,
            "USER6 product aggregation disagrees with CPC.");
    require(result.selectivity_parameter_values==342 && result.negative_selectivity_roundoff_values==negative_weights && result.max_selectivity_import_change<=1e-12,
            "USER6 selectivity import coverage changed.");
    require(result.exclusions_by_reaction.at("P13HYDROC")==excluded_p13 && result.exclusions_by_reaction.at("P14HYDROC")==excluded-excluded_p13,
            "Heavy-lump exclusion diagnostics changed.");
    for (const auto& [name,count] : result.checks_by_reaction) require(count>0 && count+result.exclusions_by_reaction.at(name)==108, "A USER6 reaction lost nodes.");
    require(report.str().find("excluded_invalid_state:negative_fraction")!=std::string::npos, "Invalid raw fractions missing from report.");
    std::cout << temperature << " C USER6: " << result.checks << " rates, " << excluded << " excluded, " << result.product_coefficient_checks
              << " CPC checks; max abs error " << result.max_absolute_error << ".\n";
}

} // namespace

int main(int argc, char* argv[]) {
    try {
        if (argc!=5) throw std::runtime_error("Expected mechanism and 510C/500C/520C snapshots.");
        mathematical_checks(); hydrodealkylation_balance_check();
        const auto network=ccr::load_mechanism(argv[1]);
        const auto baseline=ccr::load_oomf(argv[2]);
        const auto high=ccr::load_oomf(argv[4]);
        const auto low=ccr::load_oomf(argv[3], &high);
        regression(network, baseline, 510, 35, 12, 18, 4e-11, 9e-5);
        regression(network, low, 500, 25, 5, 18, 2e-10, 0.011);
        regression(network, high, 520, 40, 16, 15, 1e-12, 5e-5);
        auto changed=baseline;
        changed.variables.at("RXR1.RXR.BLK.ADS_AC_PAR").value=1e-15;
        rejected([&] { std::ostringstream out; ccr::audit_user6_snapshot(network,changed,out); }, "Nonzero acid adsorption ignored.");
        changed.variables.at("RXR1.RXR.BLK.ADS_AC_PAR").value=0;
        changed.variables.at("RXR1.RXR.BLK.ADS_ME_ARO").value=1;
        rejected([&] { std::ostringstream out; ccr::audit_user6_snapshot(network,changed,out); }, "Nonzero metal adsorption ignored.");
        changed.variables.at("RXR1.RXR.BLK.ADS_ME_ARO").value=0;
        changed.variables.at("RXR1.RXR.BLK.PP_HC_FACT").value=-2;
        rejected([&] { std::ostringstream out; ccr::audit_user6_snapshot(network,changed,out); }, "Unknown pressure branch accepted.");
        changed.variables.at("RXR1.RXR.BLK.PP_HC_FACT").value=-1;
        for (auto it=changed.variables.begin(); it!=changed.variables.end();) {
            if (it->first.find(".KFWD_")!=std::string::npos || it->first.find(".KEQ_")!=std::string::npos ||
                it->first.find(".METAL_ACT")!=std::string::npos || it->first.find(".PP_HG_FACT")!=std::string::npos ||
                it->first.find(".P_MULT_EXPON_HG")!=std::string::npos) it=changed.variables.erase(it);
            else ++it;
        }
        std::ostringstream independent;
        require(ccr::audit_user6_snapshot(network,changed,independent).mismatches==0, "Prediction uses exported factors or hydrogenolysis/metal parameters.");
        const auto acid=changed.variables.at("RXR1.RXR.BLK.ACID_ACT").value;
        changed.variables.at("RXR1.RXR.BLK.ACID_ACT").value=2*acid;
        std::ostringstream doubled_acid;
        ccr::audit_user6_snapshot(network,changed,doubled_acid);
        near(first_prediction(doubled_acid.str(),"P5HYDROC"),2*first_prediction(independent.str(),"P5HYDROC"),1e-17,"Acid activity missing from paraffin rate.");
        near(first_prediction(doubled_acid.str(),"A7HYDROCDE"),2*first_prediction(independent.str(),"A7HYDROCDE"),1e-17,"Acid activity missing from aromatic rate.");
        changed.variables.at("RXR1.RXR.BLK.ACID_ACT").value=acid;
        const auto pathway=changed.variables.at("RXR1.RXR.BLK.HYDCRACDE_ACT").value;
        changed.variables.at("RXR1.RXR.BLK.HYDCRACDE_ACT").value=2*pathway;
        std::ostringstream doubled_pathway;
        ccr::audit_user6_snapshot(network,changed,doubled_pathway);
        near(first_prediction(doubled_pathway.str(),"A7HYDROCDE"),2*first_prediction(independent.str(),"A7HYDROCDE"),1e-17,"Hydrodealkylation family mapping failed.");
        near(first_prediction(doubled_pathway.str(),"P5HYDROC"),first_prediction(independent.str(),"P5HYDROC"),1e-20,"Paraffin rate used aromatic pathway activity.");
        changed.variables.at("RXR1.RXR.BLK.HYDCRACDE_ACT").value=pathway;
        const auto w1=changed.variables.at("RXR1.RXR.BLK.P5HYDROC_PGRP_1").value;
        const auto w2=changed.variables.at("RXR1.RXR.BLK.P5HYDROC_PGRP_2").value;
        changed.variables.at("RXR1.RXR.BLK.P5HYDROC_PGRP_1").value=w1+0.01;
        changed.variables.at("RXR1.RXR.BLK.P5HYDROC_PGRP_2").value=w2-0.01;
        std::ostringstream altered_weights;
        const auto weight_result=ccr::audit_user6_snapshot(network,changed,altered_weights);
        require(weight_result.product_coefficient_mismatches==4 && weight_result.mismatches==0,"Selectivity change affected wrong bed/coefficients or altered total rates.");
        near(first_prediction(altered_weights.str(),"P5HYDROC"),first_prediction(independent.str(),"P5HYDROC"),1e-20,"Selectivity changed total kinetic rate.");
        changed.variables.at("RXR1.RXR.BLK.P5HYDROC_PGRP_1").value=w1;
        changed.variables.at("RXR1.RXR.BLK.P5HYDROC_PGRP_2").value=w2;
        const std::string a="RXR1.RXR.BLK.RATE_P5HYDROC_[1_1]", b="RXR1.RXR.BLK.RATE_P5HYDROC[1_1]";
        require((changed.variables.count(a)!=0)!=(changed.variables.count(b)!=0),"Expected exactly one RATE spelling.");
        const auto rate_key=changed.variables.count(a)?a:b;
        const auto alias=changed.variables.count(a)?b:a;
        changed.variables.emplace(alias,changed.variables.at(rate_key));
        rejected([&] { std::ostringstream out; ccr::audit_user6_snapshot(network,changed,out); },"Ambiguous RATE spelling accepted.");
        changed.variables.erase(alias);
        const auto reference_rate=changed.variables.at(rate_key).value;
        changed.variables.at(rate_key).value=reference_rate+0.1;
        std::ostringstream altered_rate;
        require(ccr::audit_user6_snapshot(network,changed,altered_rate).mismatches==1,"Reference RATE copied into prediction.");
        changed.variables.at(rate_key).value=reference_rate;
        const auto cpc=changed.variables.at("RXR1.RXR.BLK.P5HYDROC_P1_CPC").value;
        changed.variables.at("RXR1.RXR.BLK.P5HYDROC_P1_CPC").value=cpc+0.1;
        std::ostringstream altered_cpc;
        require(ccr::audit_user6_snapshot(network,changed,altered_cpc).product_coefficient_mismatches==1,"CPC target used as prediction.");
        changed.variables.at("RXR1.RXR.BLK.P5HYDROC_P1_CPC").value=cpc;
        const auto p5=changed.variables.at("RXR1.RXR.BLK.P_P5_[1_1]").value;
        changed.variables.at("RXR1.RXR.BLK.P_P5_[1_1]").value=-1e-12;
        std::ostringstream invalid_fraction;
        const auto invalid=ccr::audit_user6_snapshot(network,changed,invalid_fraction);
        require(invalid.checks==2880 && invalid.excluded_invalid_states==36,"Negative stream fraction was corrected or silently accepted.");
        changed.variables.at("RXR1.RXR.BLK.P_P5_[1_1]").value=p5;
        changed.variables.at("RXR1.RXR.BLK.P_H2_[1_1]").value=0;
        std::ostringstream zero_hydrogen;
        const auto zero=ccr::audit_user6_snapshot(network,changed,zero_hydrogen);
        require(zero.checks==2854 && zero.excluded_invalid_states==62 && zero_hydrogen.str().find("zero_hydrogen_outside_validated_domain")!=std::string::npos,
                "Zero-H2 profile node was extrapolated instead of excluded for all USER6 reactions.");
        auto unbalanced=network;
        for (auto& reaction:unbalanced.reactions) {
            if (reaction.user_class==6) { reaction.product_groups[0][0].coefficient+=1; break; }
        }
        rejected([&] { std::ostringstream out; ccr::audit_user6_snapshot(unbalanced,baseline,out); },"Unbalanced USER6 channel accepted.");
        std::cout << "USER6 analytical kinetics, stoichiometric H2, EXTGRP balances and three-regime checks passed.\n";
        return 0;
    } catch (const std::exception& e) { std::cerr << "Test failure: " << e.what() << '\n'; return 1; }
}

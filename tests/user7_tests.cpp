#include "model/products.hpp"
#include "model/user7.hpp"
#include "diagnostics/user7_audit.hpp"

#include <cmath>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>

namespace {

void require(bool ok, const std::string& reason) { if (!ok) throw std::runtime_error(reason); }
void near(double actual, double expected, double tolerance, const std::string& reason) { require(std::abs(actual-expected)<=tolerance, reason); }
template<class F> void rejected(F f, const std::string& reason) {
    bool failed=false; try { f(); } catch (const std::exception&) { failed=true; } require(failed,reason);
}

void mathematical_checks() {
    const ccr::ArrheniusParameters parameters{std::log(3600.0),0};
    ccr::User7State state{500,100000,0.2,0.1,100,0.5};
    ccr::User7Factors factors; factors.reference_pressure_Pa=100000;
    const auto calculate=[&] { return ccr::user7_zero_adsorption_rate(parameters,state,factors); };
    near(calculate().net_kmol_m3_bed_s,10,1e-12,"Independent USER7 k=3600, rho_bulk=50, yA=.2 anchor failed.");
    require(calculate().reverse_kmol_m3_bed_s==0,"Irreversible USER7 acquired a reverse term.");
    state.paraffin_mole_fraction=0.05;
    near(calculate().net_kmol_m3_bed_s,10,1e-12,"Extra paraffin multiplier entered the inferred branch.");
    state.paraffin_mole_fraction=0;
    rejected(calculate,"Zero paraffin was extrapolated outside the verified domain.");
    state.paraffin_mole_fraction=0.1;
    state.pressure_Pa*=2;
    near(calculate().net_kmol_m3_bed_s,10*std::pow(2.0,-0.7),1e-12,"Incorrect USER7 pressure dependence.");
    factors.reference_pressure_Pa*=2;
    near(calculate().net_kmol_m3_bed_s,10,1e-12,"Pressure ratio is not dimensionless.");
    state.particle_density_kg_m3=200; state.void_fraction=0.75;
    near(calculate().net_kmol_m3_bed_s,10,1e-12,"Density or porosity counted twice.");
    factors.global_activity=2; factors.catalyst_activity=3; factors.acid_activity=4;
    factors.polymerization_activity=5; factors.activity_distribution=0.5;
    near(calculate().net_kmol_m3_bed_s,600,1e-10,"USER7 activities omitted or applied twice.");
    factors.polymerization_activity=0;
    require(calculate().net_kmol_m3_bed_s==0,"Zero polymerization activity did not stop reaction.");
    factors.polymerization_activity=-1;
    rejected(calculate,"Negative activity accepted.");
    factors.polymerization_activity=1;
    state.aromatic_mole_fraction=0;
    require(calculate().net_kmol_m3_bed_s==0,"Absent aromatic produced a nonzero rate.");
    state.aromatic_mole_fraction=-1e-15;
    rejected(calculate,"Negative aromatic fraction clipped or accepted.");
    state.aromatic_mole_fraction=0.95;
    rejected(calculate,"Impossible fraction sum accepted.");
    state.aromatic_mole_fraction=0.2; state.paraffin_mole_fraction=-0.1;
    rejected(calculate,"Negative paraffin fraction accepted.");
    state.paraffin_mole_fraction=0.1; state.void_fraction=1;
    rejected(calculate,"Unit void fraction accepted.");
    state.void_fraction=0.5; state.pressure_Pa=0;
    rejected(calculate,"Zero pressure accepted.");
    state.pressure_Pa=100000; state.particle_density_kg_m3=0;
    rejected(calculate,"Zero catalyst density accepted.");
    state.particle_density_kg_m3=100; factors.reference_pressure_Pa=-1;
    rejected(calculate,"Negative reference pressure accepted.");
    factors.reference_pressure_Pa=100000; factors.pressure_exponent=std::numeric_limits<double>::quiet_NaN();
    rejected(calculate,"Nonfinite pressure exponent accepted.");
    factors.pressure_exponent=-0.7; state.temperature_K=0;
    rejected(calculate,"Zero kinetic temperature accepted.");
    state.temperature_K=std::numeric_limits<double>::quiet_NaN();
    rejected(calculate,"Nonfinite temperature accepted.");

    ccr::Reaction reaction;
    reaction.kind=ccr::ReactionKind::simple;
    reaction.reactants={{"A7",1},{"P3",1}};
    reaction.product_groups={{{"A10",1},{"H2",1}}};
    const auto source=ccr::component_source_terms(reaction,{1},10);
    near(source.at("A7"),-10,1e-14,"Aromatic consumption failed.");
    near(source.at("P3"),-10,1e-14,"Paraffin consumption was lost because its kinetic order is zero.");
    near(source.at("A10"),10,1e-14,"Heavy aromatic production failed.");
    near(source.at("H2"),10,1e-14,"H2 should be produced by USER7.");
    near(7*source.at("A7")+3*source.at("P3")+10*source.at("A10"),0,1e-12,"Carbon balance failed.");
    near(8*source.at("A7")+8*source.at("P3")+14*source.at("A10")+2*source.at("H2"),0,1e-12,"Hydrogen balance failed.");
}

void regression(const ccr::Network& network, const ccr::Snapshot& snapshot, int temperature, double absolute_cap, double relative_cap) {
    std::ostringstream report;
    const auto result=ccr::audit_user7_snapshot(network,snapshot,report);
    require(result.reactions==6 && result.balanced_channels==6 && result.candidates==648 && result.checks==648 && result.source_term_evaluations==648,
            "Incomplete USER7 reaction/node/source coverage.");
    require(result.excluded_invalid_states==0 && result.negative_reference_rates==0 && result.mismatches==0,"USER7 strict comparison failed.");
    require(result.max_absolute_error<absolute_cap && result.max_net_relative_error<relative_cap && result.max_gross_relative_error<relative_cap,
            "USER7 rate errors regressed.");
    for (const auto& [name,count]:result.checks_by_reaction) require(count==108 && result.exclusions_by_reaction.at(name)==0,"A USER7 reaction lost nodes.");
    std::cout << temperature << " C USER7: " << result.checks << " strict rate/source checks; max abs error " << result.max_absolute_error
              << ", max relative error " << result.max_net_relative_error << ".\n";
}

} // namespace

int main(int argc,char* argv[]) {
    try {
        if (argc!=5) throw std::runtime_error("Expected mechanism and 510C/500C/520C snapshots.");
        mathematical_checks();
        const auto network=ccr::load_mechanism(argv[1]);
        const auto baseline=ccr::load_oomf(argv[2]);
        const auto high=ccr::load_oomf(argv[4]);
        const auto low=ccr::load_oomf(argv[3],&high);
        regression(network,baseline,510,3.2e-21,5e-7);
        regression(network,low,500,3.2e-20,1e-5);
        regression(network,high,520,5.1e-22,4e-7);
        auto changed=baseline;
        changed.variables.at("RXR1.RXR.BLK.ADS_AC_ARO").value=1e-15;
        rejected([&] { std::ostringstream out; ccr::audit_user7_snapshot(network,changed,out); },"Small nonzero adsorption ignored.");
        changed.variables.at("RXR1.RXR.BLK.ADS_AC_ARO").value=0;
        changed.variables.at("RXR1.RXR.BLK.PP_POLY_FACT").value=-2;
        rejected([&] { std::ostringstream out; ccr::audit_user7_snapshot(network,changed,out); },"Unknown polymerization branch accepted.");
        changed.variables.at("RXR1.RXR.BLK.PP_POLY_FACT").value=-1;
        for (auto it=changed.variables.begin();it!=changed.variables.end();) {
            if (it->first.find(".KFWD_")!=std::string::npos || it->first.find(".KEQ_")!=std::string::npos ||
                it->first.find(".METAL_ACT")!=std::string::npos || it->first.find(".P_H2_[")!=std::string::npos) it=changed.variables.erase(it);
            else ++it;
        }
        std::ostringstream independent;
        require(ccr::audit_user7_snapshot(network,changed,independent).mismatches==0,"Prediction uses exported factors, H2 product pressure or extra metal activity.");
        changed.variables.at("RXR1.RXR.BLK.POLY_ACT").value=0;
        std::ostringstream zero_prediction;
        require(ccr::audit_user7_snapshot(network,changed,zero_prediction).mismatches==216,
                "Absolute tolerance accepted an identically zero USER7 implementation in one bed.");
        changed.variables.at("RXR1.RXR.BLK.POLY_ACT").value=baseline.value("RXR1.RXR.BLK.POLY_ACT");
        const std::string a="RXR1.RXR.BLK.RATE_A71POLY_[1_1]",b="RXR1.RXR.BLK.RATE_A71POLY[1_1]";
        require((changed.variables.count(a)!=0)!=(changed.variables.count(b)!=0),"Expected one RATE spelling.");
        const auto rate_key=changed.variables.count(a)?a:b,alias=changed.variables.count(a)?b:a;
        changed.variables.emplace(alias,changed.variables.at(rate_key));
        rejected([&] { std::ostringstream out; ccr::audit_user7_snapshot(network,changed,out); },"Ambiguous RATE accepted.");
        changed.variables.erase(alias);
        const auto original=changed.variables.at(rate_key).value;
        changed.variables.at(rate_key).value=original+1e-17;
        std::ostringstream altered_rate;
        require(ccr::audit_user7_snapshot(network,changed,altered_rate).mismatches==1,"Changed tiny RATE was copied or missed by a loose tolerance.");
        changed.variables.at(rate_key).value=original;
        const auto aromatic=changed.variables.at("RXR1.RXR.BLK.P_A7_[1_1]").value;
        changed.variables.at("RXR1.RXR.BLK.P_A7_[1_1]").value=-1e-12;
        std::ostringstream invalid;
        const auto invalid_result=ccr::audit_user7_snapshot(network,changed,invalid);
        require(invalid_result.checks==645 && invalid_result.excluded_invalid_states==3,"Negative aromatic fraction was not excluded for all A7 reactions.");
        changed.variables.at("RXR1.RXR.BLK.P_A7_[1_1]").value=aromatic;
        changed.variables.at("RXR1.RXR.BLK.P_P3_[1_1]").value=0;
        std::ostringstream no_paraffin;
        const auto missing=ccr::audit_user7_snapshot(network,changed,no_paraffin);
        require(missing.checks==646 && missing.excluded_invalid_states==2 && no_paraffin.str().find("zero_paraffin_outside_validated_domain")!=std::string::npos,
                "Zero P3 was extrapolated for A71/A82 instead of explicitly excluded.");
        auto unbalanced=network;
        for (auto& reaction:unbalanced.reactions) if (reaction.user_class==7) { reaction.product_groups[0][0].coefficient=2; break; }
        rejected([&] { std::ostringstream out; ccr::audit_user7_snapshot(unbalanced,baseline,out); },"Unbalanced USER7 channel accepted.");
        std::cout << "USER7 analytical kinetics, H2 production, balances, domain guards and strict three-regime validation passed.\n";
        return 0;
    } catch (const std::exception& e) { std::cerr << "Test failure: " << e.what() << '\n'; return 1; }
}

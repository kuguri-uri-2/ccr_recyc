#include "model/bed.hpp"
#include "io/stream.hpp"
#include <algorithm>
#include <cmath>
#include <cctype>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <numeric>
#include <sstream>
#include <stdexcept>
void check_impl(bool ok,int line) {if(!ok) throw std::runtime_error("Bed test failed at line "+std::to_string(line));}
#define check(x) check_impl((x),__LINE__)
template<class F> void rejected(F f) {bool bad=false;try{f();}catch(const std::exception&){bad=true;}check(bad);}
int main(int argc,char* argv[]) {
try {
    check(argc==6);
    const auto net=ccr::load_mechanism(argv[1]);
    const auto baseline=ccr::load_oomf(argv[2]),high=ccr::load_oomf(argv[4]),low=ccr::load_oomf(argv[3],&high);
    std::filesystem::create_directories("output");
    int number=0;
    for(const auto* s:{&baseline,&low,&high}) {
        const char* names[]={"output/sources_510C.txt","output/sources_500C.txt","output/sources_520C.txt"};
        const std::size_t predicted_counts[]={100,50,100},excluded_counts[]={106,107,106};
        const double assembly_caps[]={6e-16,1e-13,4e-13},prediction_caps[]={6e-11,3e-7,2e-11};
        std::ofstream out(names[number]);const auto a=ccr::audit_sources(net,*s,out);
        check(a.assembly_checks==5400&&a.assembly_differences==0&&a.max_assembly_error<1e-10);
        check(a.predicted_checks==predicted_counts[number]&&a.excluded_nodes==excluded_counts[number]&&a.predicted_differences==0);
        check(a.max_assembly_error<assembly_caps[number]&&a.max_predicted_error<prediction_caps[number]);
        std::cout<<"Sources: assembly="<<a.assembly_checks<<", max="<<a.max_assembly_error
                 <<"; predicted="<<a.predicted_checks<<", differences="<<a.predicted_differences
                 <<", excluded nodes="<<a.excluded_nodes<<", max="<<a.max_predicted_error<<'\n';
        ++number;
    }
    const auto inlet=ccr::load_stream(argv[5],net);
    std::vector<double> y;for(const auto& name:net.species) y.push_back(inlet.mole_fractions.at(name));
    const ccr::BedKinetics original(net,baseline,1);
    const auto rates=original.rates(inlet.temperature_C+273.15,inlet.pressure_kPa*1000,y);
    // Delete all calculated profiles/targets. Only active parameter inputs remain.
    auto stripped=baseline;
    for(auto it=stripped.variables.begin();it!=stripped.variables.end();) {
        const auto& k=it->first;
        if(k.find(".RATE_")!=std::string::npos||k.find(".KFWD_")!=std::string::npos||k.find(".KEQ_")!=std::string::npos||
           k.find(".NGEN_")!=std::string::npos||(k.find(".P_")!=std::string::npos&&k.find('[')!=std::string::npos)||k.find(".TEMP_")!=std::string::npos||
           k.find(".PRES_")!=std::string::npos||k.find("_CPC")!=std::string::npos||k.find("_PC")!=std::string::npos)
            it=stripped.variables.erase(it);else ++it;
    }
    const ccr::BedKinetics independent(net,stripped,1);
    check(independent.rates(inlet.temperature_C+273.15,inlet.pressure_kPa*1000,y)==rates);
    auto disabled=stripped;disabled.variables.at("RXR1.RXR.BLK.GLOBAL_ACTIVITY").value=0;
    const ccr::BedKinetics inactive(net,disabled,1);
    std::vector<double> full_flows=y;for(auto& f:full_flows) f*=inlet.molar_flow_kmol_h/3600;
    const auto no_reaction=ccr::integrate_material(inactive,783.15,inlet.pressure_kPa*1000,full_flows,29.01785714285714);
    check(no_reaction.complete&&no_reaction.component_flows_kmol_s==full_flows);
    const auto short_bed=ccr::integrate_material(independent,783.15,inlet.pressure_kPa*1000,full_flows,.0001);
    check(short_bed.complete);
    const auto element_in=ccr::elemental_flows(net,full_flows),element_out=ccr::elemental_flows(net,short_bed.component_flows_kmol_s);
    check(std::abs(element_in[0]-element_out[0])<1e-10&&std::abs(element_in[1]-element_out[1])<1e-10);
    for(double f:short_bed.component_flows_kmol_s) check(f>=0);
    auto changed=y;changed[0]=-1e-18;rejected([&]{independent.rates(783.15,420835,changed);});
    changed=y;changed[0]+=.01;rejected([&]{independent.rates(783.15,420835,changed);});
    rejected([&]{independent.assemble({1});});
    auto unsupported=baseline;unsupported.variables.at("RXR1.RXR.BLK.ADS_ME_NAP").value=1;
    rejected([&]{ccr::BedKinetics invalid(net,unsupported,1);});
    // Analytic reversible isomerization: total flow 1, k=1, Keq=1.
    // dA/dV=B-A => A(V)=0.5+(A0-0.5)*exp(-2V).
    auto scalar=net;scalar.reactions.resize(1);auto params=baseline;
    const std::string p="RXR1.RXR.BLK.";
    auto set=[&](const std::string& key,double value){params.variables.at(p+key).value=value;};
    set("PARTICLE_DENSITY",9000);set("VOID_FRACTION",.6);
    set("GLOBAL_ACTIVITY",1);set("CATACT_ACT",1);set("ACID_ACT",1);set("MBPISOM_ACT",1);set("P_MULT_EXPON_ISO",0);
    std::string key=scalar.reactions[0].name;
    for(auto& c:key) c=static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
    set("LN_A_"+key,0);set("EA_OVER_R_"+key,0);set("KREV_FACT_"+key,100);
    for(int j=1;j<=4;++j) set("KREV_COEF_"+std::to_string(j)+"_"+key,0);
    const auto position=[&](const std::string& name){return std::find(net.species.begin(),net.species.end(),name)-net.species.begin();};
    const auto ia=position(scalar.reactions[0].reactants[0].species),ib=position(scalar.reactions[0].product_groups[0][0].species);
    std::vector<double> flows(net.species.size());flows[ia]=.2;flows[ib]=.8;
    const ccr::BedKinetics simple(scalar,params,1);
    ccr::MaterialOptions options;options.relative_tolerance=1e-5;
    const auto solved=ccr::integrate_material(simple,700,100000,flows,1,options);
    const double exact=.5-.3*std::exp(-2),error=std::abs(solved.component_flows_kmol_s[ia]-exact);
    check(solved.complete&&solved.reached_volume_m3==1&&error<5e-4);
    check(std::abs(std::accumulate(solved.component_flows_kmol_s.begin(),solved.component_flows_kmol_s.end(),0.0)-1)<1e-12);
    options.relative_tolerance=1e-6;
    const auto refined=ccr::integrate_material(simple,700,100000,flows,1,options);
    check(refined.complete&&std::abs(refined.component_flows_kmol_s[ia]-exact)<error*.6);
    const auto zero=ccr::integrate_material(simple,700,100000,flows,0);check(zero.complete&&zero.component_flows_kmol_s==flows);
    options.max_attempts=1;check(!ccr::integrate_material(simple,700,100000,flows,1,options).complete);
    options.relative_tolerance=0;rejected([&]{ccr::integrate_material(simple,700,100000,flows,1,options);});
    // EXT1 nominal RC consumes every selected aromatic. At zero A6 and positive
    // A7 it points outside the nonnegative cone: report a boundary, never clip.
    auto boundary=net;boundary.reactions={net.reactions.back()};
    const ccr::BedKinetics boundary_model(boundary,baseline,1);
    std::fill(flows.begin(),flows.end(),0);flows[position("H2")]=.6;flows[position("A7")]=.4;
    const auto stopped=ccr::integrate_material(boundary_model,783.15,420835,flows,.001);
    check(!stopped.complete&&stopped.reached_volume_m3==0&&stopped.stop_reason.rfind("outward_source_at_zero_component_",0)==0);
    for(double flow:stopped.component_flows_kmol_s) check(flow>=0);
    std::cout<<"Bed tests passed; analytic error="<<error<<", refined="<<std::abs(refined.component_flows_kmol_s[ia]-exact)<<'\n';
    return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}

#include "model/thermo.hpp"
#include <algorithm>
#include <cctype>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
void check_impl(bool ok,int line){if(!ok) throw std::runtime_error("Thermo test failed at line "+std::to_string(line));}
#define check(x) check_impl((x),__LINE__)
template<class F> void rejected(F f){bool bad=false;try{f();}catch(const std::exception&){bad=true;}check(bad);}
int main(int argc,char* argv[]){try{
    check(argc==5);const auto net=ccr::load_mechanism(argv[1]);const auto snapshot=ccr::load_oomf(argv[2]);
    const auto real=ccr::load_ideal_thermo(argv[3],net);
    check(real.minimum_temperature_K()==550&&real.maximum_temperature_K()==850);
    std::ifstream holdout(argv[4]);check(bool(holdout));std::string line;std::size_t count=0;
    double max_equivalent_K=0,max_cp_relative=0;
    std::filesystem::create_directories("output");std::ofstream report("output/thermo_validation.txt");report<<std::setprecision(16);
    report<<"COMPONENT ENTHALPY HOLDOUT CHECK\nIndependent midpoint queries on detached HYSYS Fluid; no plant outlet/profile input.\n"
          <<"Cubic Hermite interpolation of P->0 vapor enthalpy including formation; Cp is dh/dT.\n"
          <<"Criterion: abs(h-h_ref)/Cp_ref <= 1e-4 K; relative Cp error <= 1e-5.\n"
          <<"Species\tT_K\tH_J_kmol\tH_reference\tAbs_error_over_Cp_K\tCp_relative_error\n";
    while(std::getline(holdout,line)) {
        if(line.empty()||line[0]=='#') continue;
        std::istringstream row(line);std::string name,extra;double T,h,cp;
        check(bool(row>>name>>T>>h>>cp)&&!(row>>extra));
        const auto it=std::find(net.species.begin(),net.species.end(),name);check(it!=net.species.end());
        const auto index=static_cast<std::size_t>(it-net.species.begin());
        const double predicted=real.enthalpies(T)[index],predicted_cp=real.heat_capacities(T)[index];
        const double e=std::abs(predicted-h)/cp,ec=std::abs(predicted_cp-cp)/cp;
        max_equivalent_K=std::max(max_equivalent_K,e);max_cp_relative=std::max(max_cp_relative,ec);
        check(e<1e-4&&ec<1e-5);++count;
        report<<name<<'\t'<<T<<'\t'<<predicted<<'\t'<<h<<'\t'<<e<<'\t'<<ec<<'\n';
    }
    check(holdout.eof()&&count==600);
    report<<"SUMMARY\nHoldout points: "<<count<<"\nMax enthalpy error/Cp, K: "<<max_equivalent_K<<"\nMax relative Cp error: "<<max_cp_relative<<'\n';
    check(bool(report));
    rejected([&]{real.enthalpies(549.99);});rejected([&]{real.heat_capacities(850.01);});
    // Synthetic two-component reaction on the same mechanism species basis.
    auto scalar=net;scalar.reactions.resize(1);auto parameters=snapshot;
    const std::string p="RXR1.RXR.BLK.";
    auto set=[&](const std::string& key,double value){parameters.variables.at(p+key).value=value;};
    set("PARTICLE_DENSITY",9000);set("VOID_FRACTION",.6);set("P_MULT_EXPON_ISO",0);
    set("GLOBAL_ACTIVITY",1);set("CATACT_ACT",1);set("ACID_ACT",1);set("MBPISOM_ACT",1);
    auto key=scalar.reactions[0].name;for(auto& c:key)c=static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
    set("LN_A_"+key,0);set("EA_OVER_R_"+key,0);set("KREV_FACT_"+key,100);
    for(int j=1;j<=4;++j)set("KREV_COEF_"+std::to_string(j)+"_"+key,0);
    const auto position=[&](const std::string& name){return static_cast<std::size_t>(std::find(net.species.begin(),net.species.end(),name)-net.species.begin());};
    const auto a=position(scalar.reactions[0].reactants[0].species),b=position(scalar.reactions[0].product_groups[0][0].species);
    std::vector<ccr::SpeciesEnthalpy> tables;
    for(std::size_t i=0;i<net.species.size();++i) {
        const double h_ref=i==b?2e6:0;
        tables.push_back({net.species[i],{{550,h_ref-150e5,1e5},{850,h_ref+150e5,1e5}}});
    }
    const ccr::IdealGasThermo synthetic(net,tables);
    std::vector<double> flows(net.species.size());flows[a]=.8;flows[b]=.2;
    check(std::abs(synthetic.enthalpy_flow(flows,700)-4e5)<1e-7);
    check(std::abs(synthetic.temperature_for_enthalpy(flows,synthetic.enthalpy_flow(flows,731.234))-731.234)<1e-9);
    auto negative=flows;negative[0]=-1e-20;rejected([&]{synthetic.enthalpy_flow(negative,700);});
    rejected([&]{synthetic.temperature_for_enthalpy(flows,1e20);});
    auto missing=tables;missing.pop_back();rejected([&]{ccr::IdealGasThermo invalid(net,missing);});
    auto bad=tables;bad[0].points[0].cp_J_kmol_K=-1;rejected([&]{ccr::IdealGasThermo invalid(net,bad);});
    bad=tables;bad[0].points={{550,0,100},{850,100,100}};rejected([&]{ccr::IdealGasThermo invalid(net,bad);});
    std::istringstream no_header("H2 550 0 100\nH2 850 30000 100\n");rejected([&]{ccr::parse_ideal_thermo(no_header,net);});
    const ccr::BedKinetics kinetics(scalar,parameters,1);
    ccr::MaterialOptions options;options.relative_tolerance=1e-6;
    const auto adiabatic=ccr::integrate_adiabatic_ideal(kinetics,synthetic,700,100000,flows,1,options);
    const double exact_B=.5-.3*std::exp(-2),exact_T=700-20*(exact_B-.2);
    check(adiabatic.material.complete&&adiabatic.temperature_K<700&&std::abs(adiabatic.temperature_K-exact_T)<.01);
    check(std::abs(adiabatic.reached_enthalpy_W-adiabatic.inlet_enthalpy_W)<1e-5);
    const auto isothermal=ccr::integrate_material(kinetics,700,100000,flows,1,options);
    check(isothermal.complete);
    check(std::abs(synthetic.enthalpy_flow(isothermal.component_flows_kmol_s,700)-4e5)>1e5);
    auto bounded_tables=tables;
    for(auto& table:bounded_tables) {
        const double h_ref=table.species==net.species[b]?2e6:0;
        table.points={{699.9,h_ref-1e4,1e5},{850,h_ref+150e5,1e5}};
    }
    const ccr::IdealGasThermo bounded(net,bounded_tables);
    const auto stopped=ccr::integrate_adiabatic_ideal(kinetics,bounded,700,100000,flows,1,options);
    check(!stopped.material.complete&&stopped.material.reached_volume_m3<1&&stopped.temperature_K>=699.9);
    for(double f:stopped.material.component_flows_kmol_s) check(f>=0);
    // Heat of formation is already in h; a separate reaction-heat source would
    // double the cooling and fail this analytical temperature relation.
    report<<"Synthetic adiabatic T_K: "<<adiabatic.temperature_K<<"\nAnalytical T_K: "<<exact_T
          <<"\nEnergy residual W: "<<adiabatic.reached_enthalpy_W-adiabatic.inlet_enthalpy_W<<'\n';
    check(bool(report));
    std::cout<<"Thermo tests: "<<count<<" holdouts, max h/Cp error "<<max_equivalent_K<<" K, max Cp relative error "<<max_cp_relative
             <<"; analytical adiabatic T="<<exact_T<<", calculated="<<adiabatic.temperature_K<<" K.\n";
    return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}

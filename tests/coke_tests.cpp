#include "model/coke.hpp"
#include "diagnostics/coke_audit.hpp"
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
void check_impl(bool b,int line) { if(!b) throw std::runtime_error("Coke validation failed at line "+std::to_string(line)); }
#define check(b) check_impl((b),__LINE__)
template<class F> void rejected(F f) { bool bad=false; try{f();}catch(const std::exception&){bad=true;}check(bad); }
int main(int argc,char* argv[]) {
 try {
    check(argc==5);
    ccr::CokeState s{500,100000,.5,{{"NP6",6,14,.2,2,true},{"A6",6,6,.1,1,false}}};
    ccr::CokeFactors f;f.particle_density=100;f.void_fraction=.5;f.reference_pressure=100000;f.pressure_exponent=0;f.hydrogen_exponent=0;
    f.coke_carbon=6;f.coke_hydrogen=6;
    const auto r=ccr::coke_rate({std::log(3600.0),0},s,f);
    check(std::abs(r.rate-20)<1e-12 && std::abs(r.h2hc-5.0/3)<1e-12);
    check(r.coke_coefficient==1 && r.hydrogen_coefficient==4);
    check(std::abs(r.sources.at("NP6")+20)<1e-12 && std::abs(r.sources.at("H2")-80)<1e-12);
    check(std::abs(6*r.sources.at("NP6")+6*r.sources.at("Coke"))<1e-12);
    check(std::abs(14*r.sources.at("NP6")+6*r.sources.at("Coke")+2*r.sources.at("H2"))<1e-12);
    auto sparse=s;
    sparse.c6plus.push_back({"P14",14,30,0,2,true});
    const auto fixed=ccr::coke_rate({std::log(3600.0),0},sparse,f);
    const auto weighted=ccr::coke_rate_weighted({std::log(3600.0),0},sparse,f,0);
    check(fixed.sources.at("P14")<0&&weighted.sources.at("P14")==0);
    check(std::abs(weighted.sources.at("NP6")+2*weighted.rate)<1e-12);
    check(std::abs(6*weighted.sources.at("NP6")+6*weighted.sources.at("Coke"))<1e-12);
    check(std::abs(14*weighted.sources.at("NP6")+6*weighted.sources.at("Coke")+2*weighted.sources.at("H2"))<1e-12);
    sparse.c6plus[0].mole_fraction=0;
    const auto empty_pool=ccr::coke_rate_weighted({std::log(3600.0),0},sparse,f,0);
    check(empty_pool.rate==0&&empty_pool.sources.at("Coke")==0);
    f.hydrogen_exponent=-1.5;f.base_h2hc=r.h2hc;s.hydrogen_mole_fraction=.25;
    check(std::abs(ccr::coke_rate({std::log(3600.0),0},s,f).rate-20*std::pow(2,1.5))<1e-10);
    s.c6plus[0].mole_fraction=-1e-15;rejected([&]{ccr::coke_rate({0,0},s,f);});
    check(ccr::site_activity(2,{1,2,3,0,0},2,3)==102);
    rejected([]{ccr::site_activity(2,{-1,0,0,0,0});});
    const auto coc=ccr::steady_coc({12,24},1200);check(coc[0]==1&&coc[1]==3);
    rejected([]{ccr::steady_coc({12},0);});
    const auto net=ccr::load_mechanism(argv[1]);
    const auto baseline=ccr::load_oomf(argv[2]),high=ccr::load_oomf(argv[4]),low=ccr::load_oomf(argv[3],&high);
    std::filesystem::create_directories("output");
    int index=0;
    for(const auto* snap:{&baseline,&low,&high}) {
        const int counts[]={210,225,165},excluded[]={114,99,159};
        const double caps[]={8e-14,7e-12,2e-14};
        const double activity_caps[]={1e-9,1e-7,1e-8};
        const char* names[]={"output/coke_510C.txt","output/coke_500C.txt","output/coke_520C.txt"};
        std::ofstream out(names[index]);const auto a=ccr::audit_coke(net,*snap,out);
        check(a.checks==counts[index]&&a.excluded==excluded[index]&&a.mismatches==a.activity_differences&&a.max_activity_error<activity_caps[index]&&a.activity_checks==6&&a.coefficient_checks==18&&a.max_error<caps[index]);
        std::cout<<names[index]<<": "<<a.checks<<" rate checks, "<<a.excluded<<" excluded, max error "<<a.max_error<<"\n";++index;
    }
    auto changed=baseline;
    for(auto it=changed.variables.begin();it!=changed.variables.end();) {
        const auto& k=it->first;
        if(k.find(".KFWD_")!=std::string::npos||k.find(".PARSUM_")!=std::string::npos||k.find(".NAPSUM_")!=std::string::npos||k.find(".AROSUM_")!=std::string::npos||k.find(".H2HC_")!=std::string::npos) it=changed.variables.erase(it);else ++it;
    }
    std::ostringstream independent;const auto original=ccr::audit_coke(net,changed,independent);check(original.mismatches==original.activity_differences);
    changed.variables.at("RXR1.RXR.BLK.RATE_PTOCOKE_[1_1]").value+=.1;
    std::ostringstream altered;check(ccr::audit_coke(net,changed,altered).mismatches==original.mismatches+1);
    changed=baseline;changed.variables.at("RXR1.RXR.BLK.P_P14_[1_1]").value=-1e-12;
    std::ostringstream invalid;auto a=ccr::audit_coke(net,changed,invalid);check(a.checks==207&&a.excluded==117);
    changed=baseline;changed.variables.at("RXR1.RXR.BLK.NTOCOKE_N14_RC").value=2;
    rejected([&]{std::ostringstream out;ccr::audit_coke(net,changed,out);});
    std::cout<<"Coke kinetics, stoichiometry, activity, circulation and independence checks passed.\n";
    return 0;
 }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}

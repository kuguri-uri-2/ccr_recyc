#include "outlet.hpp"
#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>

namespace ccr {
OutletTraceCorrection correct_outlet_traces(const Network& net,const IdealGasThermo& thermo,
    const std::vector<double>& mw,const std::vector<double>& raw,double T,double limit) {
    if(raw.size()!=net.species.size()||mw.size()!=raw.size()||
       !std::isfinite(limit)||limit<0||limit>1e-7||!std::isfinite(T))
        throw std::invalid_argument("Invalid outlet trace correction inputs.");
    OutletTraceCorrection r;r.raw_flows_kmol_s=raw;r.flows_kmol_s=raw;
    r.raw_temperature_K=T;r.temperature_K=T;
    double total=0,negative=0;
    for(std::size_t i=0;i<raw.size();++i) {
        if(!std::isfinite(raw[i])||!std::isfinite(mw[i])||mw[i]<=0)
            throw std::invalid_argument("Nonfinite flow or invalid molecular weight in outlet correction.");
        total+=raw[i];if(raw[i]<0)negative-=raw[i];
    }
    if(total<=0)throw std::invalid_argument("Nonpositive outlet flow.");
    r.negative_fraction=negative/total;
    if(negative==0) {r.success=true;r.reason="not_needed";return r;}
    if(limit==0) {r.reason="disabled";return r;}
    if(r.negative_fraction>limit) {r.reason="negative_trace_budget_exceeded";return r;}
    const auto& eligible=thermo.trace_eligible();
    const auto atoms=nominal_atom_counts(net);
    auto corrected=raw;
    const auto index=[&](const char* name) {
        const auto it=std::find(net.species.begin(),net.species.end(),name);
        if(it==net.species.end())throw std::invalid_argument("Methane and H2 required for outlet correction.");
        return static_cast<std::size_t>(it-net.species.begin());
    };
    const auto methane=index("P1"),hydrogen=index("H2");
    for(std::size_t i=0;i<raw.size();++i) if(raw[i]<0) {
        if(!eligible[i]) {r.reason="negative_nontrace_component";return r;}
        const double q=-raw[i],C=atoms[i][0],H=atoms[i][1];
        corrected[i]=0;corrected[methane]-=C*q;corrected[hydrogen]+=(4*C-H)*q/2;
    }
    if(std::any_of(corrected.begin(),corrected.end(),[](double f){return f<0;})) {
        r.reason="insufficient_projection_donor";return r;
    }
    double new_T=0;
    const double enthalpy=thermo.enthalpy_flow(raw,T,limit);
    try {new_T=thermo.temperature_for_enthalpy(corrected,enthalpy);}
    catch(const std::exception&) {r.reason="projection_temperature_out_of_range";return r;}
    const auto before=elemental_flows(net,raw),after=elemental_flows(net,corrected);
    r.carbon_residual=after[0]-before[0];r.hydrogen_residual=after[1]-before[1];
    r.energy_residual_W=thermo.enthalpy_flow(corrected,new_T)-enthalpy;
    for(std::size_t i=0;i<raw.size();++i) {
        const double delta=corrected[i]-raw[i];r.mole_change_kmol_s+=delta;r.mass_change_kg_h+=3600*mw[i]*delta;
    }
    r.flows_kmol_s=std::move(corrected);r.temperature_K=new_T;
    r.success=true;r.applied=true;r.reason="nominal_CH_enthalpy_projection";return r;
}
}

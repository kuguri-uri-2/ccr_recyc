#include "model/bed_balance.hpp"
#include "solvers/flow_solver.hpp"
#include <numeric>

namespace ccr {
AdiabaticResult integrate_adiabatic_ideal(const BedKinetics& kinetics,const IdealGasThermo& thermo,double T,double P,
    const std::vector<double>& inlet,double volume,const MaterialOptions& options) {
    return integrate_adiabatic_ideal_pressure_drop(kinetics,thermo,T,P,0,inlet,volume,options);
}
AdiabaticResult integrate_adiabatic_ideal_pressure_drop(const BedKinetics& kinetics,const IdealGasThermo& thermo,double T,double P,
    double pressure_drop,const std::vector<double>& inlet,double volume,const MaterialOptions& options,double limit,
    CokeConsumption coke_consumption,const PackedBedHydraulics* hydraulics,const BedActivityProfile& profile) {
    detail::AdiabaticBedBalance balance(kinetics,thermo,T,P,pressure_drop,inlet,volume,limit,
        coke_consumption,hydraulics,profile);
    AdiabaticResult result;
    result.inlet_enthalpy_W=balance.inlet_enthalpy_W();
    const auto temperature_at=[&](const std::vector<double>& flows) {
        return thermo.temperature_for_enthalpy(flows,result.inlet_enthalpy_W,limit);
    };
    const auto rhs=[&](double location,const std::vector<double>& state) {
        const auto& flows=balance.component_flows(state);
        const double temperature=temperature_at(flows);
        return balance.derivative(location,flows,temperature,balance.pressure(location,state));
    };
    std::vector<double> lower(inlet.size(),0);
    const double total=std::accumulate(inlet.begin(),inlet.end(),0.0);
    for(std::size_t i=0;i<lower.size();++i) if(thermo.trace_eligible()[i]) lower[i]=-limit*total;
    std::vector<double> initial_state=inlet;
    if(hydraulics) {
        // Scale the solver's error by the accumulated loss, even when it is
        // small compared with the inlet pressure.
        initial_state.push_back(0);
        lower.push_back(0);
    }
    // Empty-bed residence time integrated over the accepted ideal-gas profile.
    constexpr double R=8314.46261815324;
    double last_volume=0,last_inverse_flow=P/(total*R*T);
    const auto observe=[&](double reached,const std::vector<double>& state) {
        const auto& f=balance.component_flows(state);
        const double temperature=temperature_at(f);
        const double inverse_flow=balance.pressure(reached,state)/(std::accumulate(f.begin(),f.end(),0.0)*R*temperature);
        result.residence_time_s+=(reached-last_volume)*(last_inverse_flow+inverse_flow)/2;
        last_volume=reached;
        last_inverse_flow=inverse_flow;
    };
    result.material=detail::integrate_flows(rhs,initial_state,volume,options,lower,observe,hydraulics?1:0);
    result.outlet_pressure_Pa=balance.pressure(result.material.reached_volume_m3,result.material.component_flows_kmol_s);
    if(hydraulics) result.material.component_flows_kmol_s.pop_back();
    result.temperature_K=temperature_at(result.material.component_flows_kmol_s);
    result.reached_enthalpy_W=thermo.enthalpy_flow(result.material.component_flows_kmol_s,result.temperature_K,limit);
    return result;
}
}

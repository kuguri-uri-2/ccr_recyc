#include "bed_balance.hpp"
#include "hydraulics.hpp"
#include <cmath>
#include <numeric>
#include <stdexcept>

namespace ccr::detail {
std::vector<double> isothermal_bed_derivative(const BedKinetics& k,double T,double P,const std::vector<double>& f) {
    double total=0;
    for(double x:f) {
        if(!std::isfinite(x)||x<0) throw std::runtime_error("Material solver received nonphysical component flow.");
        total+=x;
    }
    if(!std::isfinite(total)||total<=0) throw std::runtime_error("Material solver requires positive total flow.");
    auto y=f;for(auto& x:y) x/=total;
    return k.sources(T,P,y);
}

AdiabaticBedBalance::AdiabaticBedBalance(const BedKinetics& kinetics, const IdealGasThermo& thermo,
    double T, double P, double pressure_drop, const std::vector<double>& inlet, double volume,
    double limit, CokeConsumption consumption, const PackedBedHydraulics* hydraulics,
    const BedActivityProfile& profile)
    : kinetics_(kinetics), inlet_pressure_Pa_(P), prescribed_drop_Pa_(pressure_drop),
      volume_m3_(volume), trace_limit_(limit), coke_consumption_(consumption), hydraulics_(hydraulics),
      profile_(profile) {
    if(!std::isfinite(P)||P<=0||!std::isfinite(pressure_drop)||pressure_drop<0||pressure_drop>=P)
        throw std::invalid_argument("Invalid prescribed bed pressure drop.");
    if(volume==0&&pressure_drop!=0)
        throw std::invalid_argument("A zero-volume bed cannot have a prescribed distributed pressure drop.");
    inlet_enthalpy_W_=thermo.enthalpy_flow(inlet,T,limit);
    if(hydraulics&&pressure_drop!=0)
        throw std::invalid_argument("Cannot prescribe pressure loss with Ergun hydraulics.");
}

double AdiabaticBedBalance::pressure(double location, const std::vector<double>& state) const {
    return hydraulics_ ? inlet_pressure_Pa_*(1-state.back())
        : inlet_pressure_Pa_-(volume_m3_>0?prescribed_drop_Pa_*location/volume_m3_:0);
}

const std::vector<double>& AdiabaticBedBalance::component_flows(const std::vector<double>& state) {
    if(!hydraulics_) return state;
    flow_buffer_.assign(state.begin(),state.end()-1);
    return flow_buffer_;
}

std::vector<double> AdiabaticBedBalance::derivative(double location, const std::vector<double>& f,
    double T, double P) const {
    const double total=std::accumulate(f.begin(),f.end(),0.0);
    auto y=f;
    for(auto& x:y) x/=total;
    if(P<=0) throw std::domain_error("Ergun pressure loss exhausts bed inlet pressure.");
    const double relative_location=volume_m3_>0?location/volume_m3_:0;
    const double activity=profile_.intercept+profile_.coefficient*std::exp(-profile_.exponent*relative_location);
    auto sources=kinetics_.sources_with_signed_traces(T,P,y,trace_limit_,coke_consumption_,activity);
    if(hydraulics_) sources.push_back(hydraulics_->pressure_loss_Pa_per_m3(f,T,P)/inlet_pressure_Pa_);
    return sources;
}
}

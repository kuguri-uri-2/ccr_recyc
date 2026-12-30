#include "hydraulics.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>
namespace ccr {
namespace {
constexpr double R=8314.46261815324;
bool positive(double value) {return std::isfinite(value)&&value>0;}
}
double reactor_inlet_gap_pressure_drop(double K,double n,double m,double T,double P) {
    if(!std::isfinite(K)||K<0||!std::isfinite(n)||n<=0||!std::isfinite(m)||m<=0||
       !std::isfinite(T)||T<=0||!std::isfinite(P)||P<=0)
        throw std::invalid_argument("Invalid lumped pressure-loss inputs.");
    const double drop=K*n*m*R*T/P;
    if(!std::isfinite(drop))throw std::invalid_argument("Nonfinite lumped pressure loss.");
    return drop;
}

GasTransport::GasTransport(const std::vector<CriticalProperties>& properties,const std::vector<double>& mw,
                           std::size_t coke_index):coke_(coke_index) {
    if(properties.size()!=mw.size()||coke_>=mw.size())
        throw std::invalid_argument("Gas transport properties must cover the reactor components.");
    components_.resize(mw.size());
    for(std::size_t i=0;i<mw.size();++i) {
        if(i==coke_) continue;
        const auto& c=properties[i];
        const double z=0.29056-0.08775*c.acentricity;
        if(!positive(mw[i])||!positive(c.temperature_K)||!positive(c.pressure_Pa)||!positive(z))
            throw std::invalid_argument("Invalid component data for bed gas transport.");
        components_[i]={mw[i],c.temperature_K,z,R*c.temperature_K*z/c.pressure_Pa};
    }
}

BedGasProperties GasTransport::evaluate(const std::vector<double>& flows,double T,double P) const {
    if(!positive(T)||!positive(P)||flows.size()!=components_.size())
        throw std::domain_error("Invalid gas state for bed pressure loss.");
    double moles=0,mass=0,critical_temperature=0,critical_z=0,critical_volume=0;
    for(std::size_t i=0;i<flows.size();++i) {
        if(i==coke_) continue;
        // Signed solver traces contribute no physical gas to the transport calculation.
        const double flow=std::max(0.0,flows[i]);
        const auto& c=components_[i];
        moles+=flow;
        mass+=flow*c.molecular_weight;
        critical_temperature+=flow*c.critical_temperature;
        critical_z+=flow*c.critical_compressibility;
        critical_volume+=flow*c.critical_volume;
    }
    if(!positive(moles)) throw std::domain_error("Bed pressure loss requires positive gas flow.");
    const double Tc=critical_temperature/moles;
    const double Pc_bar=R*Tc*critical_z/critical_volume/1e5;
    const double mw=mass/moles;
    const double Tr=T/Tc;
    // Low-pressure Lucas correlation for pseudocritical mixture properties.
    // Tc [K], Pc [bar], MW [kg/kmol], xi in inverse micropoise.
    const double xi=0.176*std::pow(Tc/(std::pow(mw,3)*std::pow(Pc_bar,4)),1.0/6);
    const double viscosity=1e-7*(0.807*std::pow(Tr,0.618)-0.357*std::exp(-0.449*Tr)
                                 +0.340*std::exp(-4.058*Tr)+0.018)/xi;
    const double volume_flow=moles*R*T/P;
    return {volume_flow,mass/volume_flow,viscosity};
}

PackedBedHydraulics::PackedBedHydraulics(const GasTransport& gas,double volume,double length,
                                       double void_fraction,double diameter,double factor):gas_(gas) {
    if(!positive(volume)||!positive(length)||!positive(void_fraction)||void_fraction>=1||
       !positive(diameter)||!std::isfinite(factor)||factor<0)
        throw std::invalid_argument("Invalid packed-bed geometry or pressure-drop factor.");
    area_m2_=volume/length;
    const double solid=1-void_fraction;
    const double scale=factor/(void_fraction*void_fraction*void_fraction*area_m2_);
    // dV = area * dz converts each Ergun gradient term from Pa/m to Pa/m³.
    viscous_=scale*150*solid*solid/(diameter*diameter);
    inertial_=scale*1.75*solid/diameter;
}

double PackedBedHydraulics::pressure_loss_Pa_per_m3(const std::vector<double>& flows,double T,double P) const {
    const auto gas=gas_.evaluate(flows,T,P);
    const double velocity=gas.volume_flow_m3_s/area_m2_;
    return velocity*(viscous_*gas.viscosity_Pa_s+inertial_*gas.density_kg_m3*velocity);
}
}

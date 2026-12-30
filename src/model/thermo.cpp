#include "thermo.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <regex>
#include <stdexcept>

namespace ccr {
IdealGasThermo::IdealGasThermo(const Network& net,std::vector<SpeciesEnthalpy> data) {
    if(net.species.empty()||data.size()!=net.species.size()) throw std::invalid_argument("Thermo requires every mechanism species, including COKE.");
    std::map<std::string,SpeciesEnthalpy> by_name;
    for(auto& item:data) if(!by_name.emplace(item.species,std::move(item)).second) throw std::invalid_argument("Duplicate thermo species.");
    minimum_=0;maximum_=std::numeric_limits<double>::infinity();
    for(const auto& name:net.species) {
        auto found=by_name.find(name);if(found==by_name.end()) throw std::invalid_argument("Missing thermo species: "+name);
        auto& points=found->second.points;
        if(points.size()<2) throw std::invalid_argument("At least two ordered enthalpy points per species are required.");
        for(std::size_t j=0;j<points.size();++j) {
            const auto& a=points[j];
            if(!std::isfinite(a.temperature_K)||a.temperature_K<=0||!std::isfinite(a.enthalpy_J_kmol)||!std::isfinite(a.cp_J_kmol_K)||a.cp_J_kmol_K<=0)
                throw std::invalid_argument("Invalid component thermodynamic data: "+name);
            if(j==0) continue;
            const auto& b=points[j-1];const double dt=a.temperature_K-b.temperature_K;
            if(dt<=0||a.enthalpy_J_kmol<=b.enthalpy_J_kmol) throw std::invalid_argument("Nonmonotone enthalpy table: "+name);
            const double secant=(a.enthalpy_J_kmol-b.enthalpy_J_kmol)/dt;
            const double c2=3*secant-2*b.cp_J_kmol_K-a.cp_J_kmol_K,c3=-2*secant+b.cp_J_kmol_K+a.cp_J_kmol_K;
            // Check the minimum of the quadratic derivative on the whole cell.
            if(c3>0) {
                const double u=-c2/(3*c3);
                if(u>0&&u<1&&b.cp_J_kmol_K+2*c2*u+3*c3*u*u<=0) throw std::invalid_argument("Nonpositive interpolated Cp: "+name);
            }
        }
        minimum_=std::max(minimum_,points.front().temperature_K);maximum_=std::min(maximum_,points.back().temperature_K);
        data_.push_back(std::move(found->second));
        std::smatch match;
        trace_eligible_.push_back(name!="COKE"&&std::regex_search(name,match,std::regex("([0-9]+)$"))&&std::stoi(match[1])>=6);
    }
    if(minimum_>=maximum_) throw std::invalid_argument("Thermo species have no common temperature interval.");
}
void IdealGasThermo::check_temperature(double T) const {
    if(!std::isfinite(T)) throw std::invalid_argument("Nonfinite thermodynamic temperature.");
    if(T<minimum_||T>maximum_) throw ThermoRangeError("Temperature outside the component enthalpy data range.");
}
void IdealGasThermo::check_flows(const std::vector<double>& f,double limit) const {
    if(!std::isfinite(limit)||limit<0||limit>1e-4) throw std::invalid_argument("Invalid signed-trace thermo limit.");
    if(f.size()!=data_.size()) throw std::invalid_argument("Thermo flow vector size mismatch.");
    double total=0,negative=0;
    for(std::size_t i=0;i<f.size();++i) {
        const double x=f[i];
        if(!std::isfinite(x)||(x<0&&(!trace_eligible_[i]||limit==0))) throw std::invalid_argument("Thermo requires nonnegative bulk species; signed heavy traces need an explicit limit.");
        total+=x;if(x<0) negative-=x;
    }
    if(!std::isfinite(total)||total<=0) throw std::invalid_argument("Thermo requires a positive finite total flow.");
    if(negative>limit*total) throw ThermoRangeError("Signed heavy-trace thermo budget exceeded.");
}
std::pair<double,double> IdealGasThermo::evaluate(std::size_t i,double T) const {
    const auto& p=data_[i].points;
    auto it=std::upper_bound(p.begin(),p.end(),T,[](double t,const EnthalpyPoint& a){return t<a.temperature_K;});
    if(it==p.end()) --it;
    const auto& b=*it;const auto& a=*(it-1);
    const double dt=b.temperature_K-a.temperature_K,u=(T-a.temperature_K)/dt;
    const double secant=(b.enthalpy_J_kmol-a.enthalpy_J_kmol)/dt;
    const double c2=3*secant-2*a.cp_J_kmol_K-b.cp_J_kmol_K,c3=-2*secant+a.cp_J_kmol_K+b.cp_J_kmol_K;
    return {a.enthalpy_J_kmol+dt*u*(a.cp_J_kmol_K+u*(c2+u*c3)),a.cp_J_kmol_K+u*(2*c2+3*c3*u)};
}
std::vector<double> IdealGasThermo::enthalpies(double T) const {
    check_temperature(T);std::vector<double> h;for(std::size_t i=0;i<data_.size();++i) h.push_back(evaluate(i,T).first);return h;
}
std::vector<double> IdealGasThermo::heat_capacities(double T) const {
    check_temperature(T);std::vector<double> cp;for(std::size_t i=0;i<data_.size();++i) cp.push_back(evaluate(i,T).second);return cp;
}
double IdealGasThermo::enthalpy_flow(const std::vector<double>& f,double T,double limit) const {
    check_flows(f,limit);check_temperature(T);double h=0;for(std::size_t i=0;i<f.size();++i) h+=f[i]*evaluate(i,T).first;
    if(!std::isfinite(h)) throw std::overflow_error("Enthalpy flow overflow.");
    return h;
}
double IdealGasThermo::heat_capacity_flow(const std::vector<double>& f,double T,double limit) const {
    check_flows(f,limit);check_temperature(T);double cp=0;for(std::size_t i=0;i<f.size();++i) cp+=f[i]*evaluate(i,T).second;
    if(!std::isfinite(cp)||cp<=0) throw std::overflow_error("Invalid mixture heat-capacity flow.");
    return cp;
}
}

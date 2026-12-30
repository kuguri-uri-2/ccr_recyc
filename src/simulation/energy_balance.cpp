#include "model/thermo.hpp"
#include "solvers/temperature_root.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace ccr {
double IdealGasThermo::temperature_for_enthalpy(const std::vector<double>& f,double target,double limit) const {
    check_flows(f,limit);if(!std::isfinite(target)) throw std::invalid_argument("Nonfinite energy target.");
    const double hlow=enthalpy_flow(f,minimum_,limit),hhigh=enthalpy_flow(f,maximum_,limit);
    if(target<hlow||target>hhigh) throw ThermoRangeError("Adiabatic temperature outside the component enthalpy data range.");
    if(target==hlow) return minimum_;
    if(target==hhigh) return maximum_;
    const double initial=minimum_+(maximum_-minimum_)*(target-hlow)/(hhigh-hlow);
    const double tolerance=std::max(1e-7,1e-12*std::max(std::abs(hlow),std::abs(hhigh)));
    return detail::solve_temperature_root(minimum_,maximum_,initial,tolerance,
        [&](double T){return enthalpy_flow(f,T,limit)-target;},
        [&](double T){return heat_capacity_flow(f,T,limit);});
}
}

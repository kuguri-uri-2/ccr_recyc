#include "model/bed_balance.hpp"
#include "solvers/flow_solver.hpp"

namespace ccr {
MaterialResult integrate_material(const BedKinetics& k,double T,double P,const std::vector<double>& inlet,double volume,const MaterialOptions& o) {
    auto result=detail::integrate_flows([&](double,const std::vector<double>& f){return detail::isothermal_bed_derivative(k,T,P,f);},inlet,volume,o);
    if(result.complete) result.stop_reason="completed_fixed_T_P_diagnostic";
    return result;
}
}

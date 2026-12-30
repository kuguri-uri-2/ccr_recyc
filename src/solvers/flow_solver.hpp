#pragma once
#include "model/bed.hpp"
#include <functional>
namespace ccr::detail {
using FlowDerivative=std::function<std::vector<double>(double volume_m3,const std::vector<double>&)>;
using AcceptedFlowStep=std::function<void(double volume_m3,const std::vector<double>&)>;
// Shared nonnegative implicit solver for isothermal and energy-coupled flows.
MaterialResult integrate_flows(const FlowDerivative&,const std::vector<double>&,
                              double volume,const MaterialOptions&,const std::vector<double>& lower_flow_bounds = {},
                              const AcceptedFlowStep& = {},std::size_t auxiliary_states=0);
}

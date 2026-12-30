#pragma once
#include "thermo.hpp"

namespace ccr {
struct OutletTraceCorrection {
    bool success=false,applied=false;
    std::string reason;
    std::vector<double> raw_flows_kmol_s,flows_kmol_s;
    double raw_temperature_K=0,temperature_K=0;
    double negative_fraction=0,mole_change_kmol_s=0,mass_change_kg_h=0;
    double carbon_residual=0,hydrogen_residual=0,energy_residual_W=0;
};
// Numerical output projection only. Heavy negative traces are balanced against
// methane and hydrogen using nominal formulas; the original enthalpy is retained.
// Failure returns the original flows and temperature, without a partial change.
OutletTraceCorrection correct_outlet_traces(const Network&,const IdealGasThermo&,
    const std::vector<double>& molecular_weights,const std::vector<double>& flows,
    double temperature_K,double fraction_limit);
}

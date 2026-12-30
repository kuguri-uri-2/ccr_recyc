#pragma once
#include "bed.hpp"
#include <filesystem>
#include <istream>
#include <stdexcept>

namespace ccr {
class PackedBedHydraulics;
struct EnthalpyPoint {double temperature_K,enthalpy_J_kmol,cp_J_kmol_K;};
struct SpeciesEnthalpy {std::string species;std::vector<EnthalpyPoint> points;};
class ThermoRangeError:public std::domain_error {using std::domain_error::domain_error;};
// Ideal-gas enthalpy INCLUDING formation. Pressure departure is not included.
// Cubic Hermite h(T); Cp is its derivative, rather than a separate interpolant.
class IdealGasThermo {
public:
    IdealGasThermo(const Network&,std::vector<SpeciesEnthalpy>);
    double minimum_temperature_K() const {return minimum_;}
    double maximum_temperature_K() const {return maximum_;}
    std::vector<double> enthalpies(double temperature_K) const;
    std::vector<double> heat_capacities(double temperature_K) const;
    double enthalpy_flow(const std::vector<double>& flows_kmol_s,double temperature_K,double trace_limit=0) const;
    double heat_capacity_flow(const std::vector<double>& flows_kmol_s,double temperature_K,double trace_limit=0) const;
    double temperature_for_enthalpy(const std::vector<double>& flows_kmol_s,double enthalpy_W,double trace_limit=0) const;
    const std::vector<bool>& trace_eligible() const {return trace_eligible_;}
private:
    std::vector<SpeciesEnthalpy> data_;
    std::vector<bool> trace_eligible_;
    double minimum_=0,maximum_=0;
    std::pair<double,double> evaluate(std::size_t,double) const;
    void check_temperature(double) const;
    void check_flows(const std::vector<double>&,double trace_limit) const;
};
IdealGasThermo parse_ideal_thermo(std::istream&,const Network&);
IdealGasThermo load_ideal_thermo(const std::filesystem::path&,const Network&);
struct AdiabaticResult {
    MaterialResult material;
    double temperature_K=0,inlet_enthalpy_W=0,reached_enthalpy_W=0;
    double residence_time_s=0,outlet_pressure_Pa=0;
};
struct BedActivityProfile {
    double intercept=1,coefficient=0,exponent=0;
};
// Diagnostic: ideal-gas energy closure, fixed pressure, frozen activities.
// At every material evaluation, T is solved from H(F,T)=H_in independently.
AdiabaticResult integrate_adiabatic_ideal(const BedKinetics&,const IdealGasThermo&,
    double inlet_temperature_K,double pressure_Pa,const std::vector<double>& inlet_flows_kmol_s,
    double loaded_volume_m3,const MaterialOptions& = {});
// Prescribed linear bed pressure drop, or local Ergun pressure loss.
AdiabaticResult integrate_adiabatic_ideal_pressure_drop(const BedKinetics&,const IdealGasThermo&,
    double inlet_temperature_K,double inlet_pressure_Pa,double pressure_drop_Pa,
    const std::vector<double>& inlet_flows_kmol_s,double loaded_volume_m3,const MaterialOptions& = {},double signed_trace_fraction_limit=0,
    CokeConsumption = CokeConsumption::fixed,const PackedBedHydraulics* = nullptr,
    const BedActivityProfile& = {});
}

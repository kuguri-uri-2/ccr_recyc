#pragma once
#include "thermo.hpp"

namespace ccr::detail {

std::vector<double> isothermal_bed_derivative(const BedKinetics&, double temperature_K,
    double pressure_Pa, const std::vector<double>& flows);

// The ODE state contains component flows and, with Ergun hydraulics, the
// accumulated pressure loss as a fraction of the inlet pressure.
class AdiabaticBedBalance {
public:
    AdiabaticBedBalance(const BedKinetics&, const IdealGasThermo&, double inlet_temperature_K,
        double inlet_pressure_Pa, double prescribed_drop_Pa, const std::vector<double>& inlet_flows,
        double volume_m3, double trace_limit, CokeConsumption, const PackedBedHydraulics*,
        const BedActivityProfile&);

    double inlet_enthalpy_W() const { return inlet_enthalpy_W_; }
    double pressure(double volume, const std::vector<double>& state) const;
    std::vector<double> derivative(double volume, const std::vector<double>& flows,
        double temperature_K, double pressure_Pa) const;
    const std::vector<double>& component_flows(const std::vector<double>& state);

private:
    const BedKinetics& kinetics_;
    double inlet_pressure_Pa_, prescribed_drop_Pa_, volume_m3_, trace_limit_;
    CokeConsumption coke_consumption_;
    const PackedBedHydraulics* hydraulics_;
    BedActivityProfile profile_;
    double inlet_enthalpy_W_;
    std::vector<double> flow_buffer_;
};
}

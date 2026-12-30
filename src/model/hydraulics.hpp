#pragma once
#include "simulation/separator.hpp"

namespace ccr {
// HYSYS RXOPER operation 15: dP = K * n_out * m_in * Vm_out.
// K [1/m4], n [kmol/s], m [kg/s], Vm = R*T/P [m3/kmol].
// Returns the gap between consecutive reactor INLET pressures [Pa], including
// the preceding reactor's own bed pressure drop.
double reactor_inlet_gap_pressure_drop(double resistance_per_m4,double outlet_moles_kmol_s,
    double inlet_mass_kg_s,double outlet_temperature_K,double outlet_pressure_Pa);

struct BedGasProperties {
    double volume_flow_m3_s, density_kg_m3, viscosity_Pa_s;
};

class GasTransport {
public:
    GasTransport(const std::vector<CriticalProperties>&,const std::vector<double>& molecular_weights,
                 std::size_t coke_index);
    BedGasProperties evaluate(const std::vector<double>& flows,double temperature_K,double pressure_Pa) const;
private:
    struct Component {
        double molecular_weight, critical_temperature, critical_compressibility, critical_volume;
    };
    std::vector<Component> components_;
    std::size_t coke_;
};

class PackedBedHydraulics {
public:
    PackedBedHydraulics(const GasTransport&,double loaded_volume_m3,double path_length_m,
                        double void_fraction,double particle_diameter_m,double pressure_drop_factor);
    double pressure_loss_Pa_per_m3(const std::vector<double>& flows,double temperature_K,double pressure_Pa) const;
private:
    const GasTransport& gas_;
    double area_m2_, viscous_, inertial_;
};
}

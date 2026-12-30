#pragma once

#include "io/network.hpp"

namespace ccr {

struct CriticalProperties {
    double temperature_K, pressure_Pa, acentricity;
    bool hydrogen_srk_correction = false;
};

struct SeparatorPhases {
    std::vector<double> vapor_kmol_s, liquid_kmol_s;
};

std::vector<CriticalProperties> load_critical_properties(const std::filesystem::path&, const Network&);

// Isothermal SRK flash. A supplied REFSRK matrix uses Aspen's standard Soave alpha.
SeparatorPhases flash_srk(const std::vector<CriticalProperties>&, const std::vector<double>& flows_kmol_s,
                          double temperature_K, double pressure_Pa, double efficiency = 1,
                          const std::vector<double>& kij = {});
double srk_liquid_volume_flow(const std::vector<CriticalProperties>&, const std::vector<double>& flows_kmol_s,
                             double temperature_K, double pressure_Pa);

} // namespace ccr

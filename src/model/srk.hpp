#pragma once
#include "simulation/separator.hpp"
#include <utility>

namespace ccr::detail {

struct SrkFlashParameters {
    std::vector<double> z, sqrt_a, b, cross_a, initial_k;
};

bool valid_critical_properties(const CriticalProperties&);
std::pair<double,double> component_srk(const CriticalProperties&, double tr, double pr, bool aspen = false);
double srk_compressibility(double a, double b, bool vapor);
double rachford_rice_residual(const std::vector<double>& z, const std::vector<double>& k, double beta);
std::vector<double> srk_log_fugacity(const std::vector<double>& x, const std::vector<double>& sqrt_a,
    const std::vector<double>& b, const std::vector<double>& cross_a, bool vapor);
double murphree_log_ratio(double log_equilibrium_k, double efficiency);
SrkFlashParameters make_srk_flash_parameters(const std::vector<CriticalProperties>&,
    const std::vector<double>& flows, double temperature_K, double pressure_Pa, double efficiency,
    const std::vector<double>& kij);
void srk_phase_compositions(const std::vector<double>& z, const std::vector<double>& k, double beta,
    std::vector<double>& liquid, std::vector<double>& vapor);
SeparatorPhases srk_phase_flows(const std::vector<double>& flows, const std::vector<double>& k, double beta);
}

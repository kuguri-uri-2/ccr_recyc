#pragma once

#include <array>

namespace ccr {

struct ArrheniusParameters {
    double ln_A = 0.0;
    double Ea_over_R_K = 0.0;
};

struct EquilibriumParameters {
    std::array<double, 4> lnK_coefficients{};
    double factor_percent = 100.0;
};

double log_forward_constant(const ArrheniusParameters& parameters, double temperature_K);
double forward_constant(const ArrheniusParameters& parameters, double temperature_K);
double log_equilibrium_constant(const EquilibriumParameters& parameters, double temperature_K);
double equilibrium_constant(const EquilibriumParameters& parameters, double temperature_K);

} // namespace ccr

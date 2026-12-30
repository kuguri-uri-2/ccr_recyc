#include "kinetics.hpp"

#include <cmath>
#include <stdexcept>

namespace ccr {
namespace {

void positive_temperature(double temperature_K) {
    if (!std::isfinite(temperature_K) || temperature_K <= 0) {
        throw std::invalid_argument("Kinetic temperature must be finite, positive and in kelvin.");
    }
}

double checked_exp(double logarithm) {
    const double result = std::exp(logarithm);
    if (!std::isfinite(result)) throw std::overflow_error("Kinetic exponential overflow.");
    // IEEE underflow to zero is preserved; no empirical floor or clamp is added.
    return result;
}

} // namespace

double log_forward_constant(const ArrheniusParameters& parameters, double temperature_K) {
    positive_temperature(temperature_K);
    if (!std::isfinite(parameters.ln_A) || !std::isfinite(parameters.Ea_over_R_K)) {
        throw std::invalid_argument("Arrhenius parameters must be finite.");
    }
    const double result = parameters.ln_A - parameters.Ea_over_R_K / temperature_K;
    if (!std::isfinite(result)) throw std::overflow_error("Invalid Arrhenius logarithm.");
    return result;
}

double forward_constant(const ArrheniusParameters& parameters, double temperature_K) {
    return checked_exp(log_forward_constant(parameters, temperature_K));
}

double log_equilibrium_constant(const EquilibriumParameters& parameters, double temperature_K) {
    positive_temperature(temperature_K);
    if (!std::isfinite(parameters.factor_percent)) throw std::invalid_argument("Equilibrium factor must be finite.");
    for (const double coefficient : parameters.lnK_coefficients) {
        if (!std::isfinite(coefficient)) throw std::invalid_argument("Equilibrium coefficients must be finite.");
    }
    const auto& c = parameters.lnK_coefficients;
    const double result = (((c[3] / temperature_K + c[2]) / temperature_K + c[1]) /
                           temperature_K + c[0]) * parameters.factor_percent / 100.0;
    if (!std::isfinite(result)) throw std::overflow_error("Invalid equilibrium logarithm.");
    return result;
}

double equilibrium_constant(const EquilibriumParameters& parameters, double temperature_K) {
    return checked_exp(log_equilibrium_constant(parameters, temperature_K));
}

} // namespace ccr

#include "user1.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

namespace ccr {
namespace {

void positive(double value, const char* name) {
    if (!std::isfinite(value) || value <= 0) throw std::invalid_argument(std::string(name) + " must be finite and positive.");
}

void nonnegative(double value, const char* name) {
    if (!std::isfinite(value) || value < 0) throw std::invalid_argument(std::string(name) + " must be finite and nonnegative.");
}

} // namespace

User1Rate user1_zero_adsorption_rate(const ArrheniusParameters& arrhenius,
                                    const EquilibriumParameters& equilibrium,
                                    const User1State& state, const User1Factors& factors) {
    positive(state.pressure_Pa, "Absolute pressure");
    positive(state.particle_density_kg_m3, "Catalyst particle density");
    positive(factors.reference_pressure_Pa, "Reference pressure");
    nonnegative(state.reactant_mole_fraction, "Reactant mole fraction");
    nonnegative(state.product_mole_fraction, "Product mole fraction");
    if (state.reactant_mole_fraction + state.product_mole_fraction > 1.0 + 1e-12) {
        throw std::invalid_argument("USER1 reactant and product mole fractions exceed unity.");
    }
    if (!std::isfinite(state.void_fraction) || state.void_fraction < 0 || state.void_fraction >= 1) {
        throw std::invalid_argument("Void fraction must be in [0, 1).");
    }
    if (!std::isfinite(factors.pressure_exponent)) throw std::invalid_argument("Pressure exponent must be finite.");
    const double activities[] = {factors.global_activity, factors.catalyst_activity, factors.acid_activity,
                                 factors.isomer_family_activity, factors.activity_distribution};
    for (const double activity : activities) nonnegative(activity, "Activity factor");
    const double log_k = log_forward_constant(arrhenius, state.temperature_K);
    const double log_K = log_equilibrium_constant(equilibrium, state.temperature_K);
    for (const double activity : activities) if (activity == 0) return {};

    double log_scale = std::log(state.particle_density_kg_m3) + std::log1p(-state.void_fraction)
                     - std::log(3600.0)
                     + factors.pressure_exponent * (std::log(state.pressure_Pa) - std::log(factors.reference_pressure_Pa));
    for (const double activity : activities) log_scale += std::log(activity);
    if (!std::isfinite(log_scale)) throw std::overflow_error("Invalid USER1 scaling factor.");
    const double log_forward = state.reactant_mole_fraction == 0 ? -std::numeric_limits<double>::infinity()
        : log_scale + log_k + std::log(state.reactant_mole_fraction);
    const double log_reverse = state.product_mole_fraction == 0 ? -std::numeric_limits<double>::infinity()
        : log_scale + log_k + std::log(state.product_mole_fraction) - log_K;
    return rate_contributions_from_logs(log_forward, log_reverse);
}

} // namespace ccr

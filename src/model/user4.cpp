#include "user4.hpp"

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

User4Rate user4_zero_adsorption_rate(const ArrheniusParameters& arrhenius,
                                    const EquilibriumParameters& equilibrium,
                                    const User4State& state, const User4Factors& factors) {
    positive(state.pressure_Pa, "Absolute pressure");
    positive(state.particle_density_kg_m3, "Catalyst particle density");
    positive(factors.reference_pressure_Pa, "Reference pressure");
    nonnegative(state.naphthene_mole_fraction, "Naphthene mole fraction");
    nonnegative(state.aromatic_mole_fraction, "Aromatic mole fraction");
    nonnegative(state.hydrogen_mole_fraction, "Hydrogen mole fraction");
    if (state.naphthene_mole_fraction + state.aromatic_mole_fraction + state.hydrogen_mole_fraction > 1 + 1e-12) {
        throw std::invalid_argument("USER4 mole fractions exceed unity.");
    }
    if (!std::isfinite(state.void_fraction) || state.void_fraction < 0 || state.void_fraction >= 1) {
        throw std::invalid_argument("Void fraction must be in [0, 1).");
    }
    if (!std::isfinite(factors.pressure_exponent)) throw std::invalid_argument("Pressure exponent must be finite.");
    const double activities[] = {factors.global_activity, factors.catalyst_activity, factors.metal_activity,
                                 factors.dehydrogenation_activity, factors.activity_distribution};
    for (const double activity : activities) nonnegative(activity, "Activity factor");
    const double log_k = log_forward_constant(arrhenius, state.temperature_K);
    const double log_K = log_equilibrium_constant(equilibrium, state.temperature_K);
    for (const double activity : activities) if (activity == 0) return {};

    double log_scale = std::log(state.particle_density_kg_m3) + std::log1p(-state.void_fraction) - std::log(3600.0)
                     + factors.pressure_exponent * (std::log(state.pressure_Pa) - std::log(factors.reference_pressure_Pa));
    for (const double activity : activities) log_scale += std::log(activity);
    if (!std::isfinite(log_scale)) throw std::overflow_error("Invalid USER4 scaling factor.");
    const double minus_infinity = -std::numeric_limits<double>::infinity();
    const double forward = state.naphthene_mole_fraction == 0 ? minus_infinity
        : log_scale + log_k + std::log(state.naphthene_mole_fraction);
    const double reverse = state.aromatic_mole_fraction == 0 || state.hydrogen_mole_fraction == 0 ? minus_infinity
        : log_scale + log_k + std::log(state.aromatic_mole_fraction) + 3 * std::log(state.hydrogen_mole_fraction) - log_K;
    return rate_contributions_from_logs(forward, reverse);
}

} // namespace ccr

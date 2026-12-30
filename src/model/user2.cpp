#include "user2.hpp"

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

double log_scale(const User2State& state, const User2Factors& factors) {
    positive(state.temperature_K, "Temperature in K");
    positive(state.pressure_Pa, "Absolute pressure");
    positive(state.particle_density_kg_m3, "Catalyst particle density");
    positive(factors.reference_pressure_Pa, "Reference pressure");
    nonnegative(state.paraffin_mole_fraction, "Paraffin mole fraction");
    nonnegative(state.naphthene_mole_fraction, "Naphthene mole fraction");
    nonnegative(state.hydrogen_mole_fraction, "Hydrogen mole fraction");
    if (state.paraffin_mole_fraction + state.naphthene_mole_fraction + state.hydrogen_mole_fraction > 1 + 1e-12) {
        throw std::invalid_argument("USER2 mole fractions exceed unity.");
    }
    if (!std::isfinite(state.void_fraction) || state.void_fraction < 0 || state.void_fraction >= 1) {
        throw std::invalid_argument("Void fraction must be in [0, 1).");
    }
    if (!std::isfinite(factors.pressure_exponent)) throw std::invalid_argument("Pressure exponent must be finite.");
    const double activities[] = {factors.global_activity, factors.catalyst_activity,
                                 factors.ring_closure_activity, factors.activity_distribution};
    bool zero = false;
    for (const double activity : activities) {
        nonnegative(activity, "Activity factor");
        zero = zero || activity == 0;
    }
    if (zero) return -std::numeric_limits<double>::infinity();
    double result = std::log(state.particle_density_kg_m3) + std::log1p(-state.void_fraction) - std::log(3600.0)
                  + factors.pressure_exponent * (std::log(state.pressure_Pa) - std::log(factors.reference_pressure_Pa));
    for (const double activity : activities) result += std::log(activity);
    if (!std::isfinite(result)) throw std::overflow_error("Invalid USER2 scaling factor.");
    return result;
}

} // namespace

User2Rate user2_zero_adsorption_ring_closure_rate(const ArrheniusParameters& arrhenius,
                                                 const EquilibriumParameters& equilibrium,
                                                 const User2State& state, const User2Factors& factors) {
    const double scale = log_scale(state, factors);
    const double log_k = log_forward_constant(arrhenius, state.temperature_K);
    const double log_K = log_equilibrium_constant(equilibrium, state.temperature_K);
    const double minus_infinity = -std::numeric_limits<double>::infinity();
    if (scale == minus_infinity) return {};
    const double forward = state.paraffin_mole_fraction == 0 ? minus_infinity
        : scale + log_k + std::log(state.paraffin_mole_fraction);
    const double reverse = state.naphthene_mole_fraction == 0 || state.hydrogen_mole_fraction == 0 ? minus_infinity
        : scale + log_k + std::log(state.naphthene_mole_fraction) + std::log(state.hydrogen_mole_fraction) - log_K;
    return rate_contributions_from_logs(forward, reverse);
}

User2Rate user2_zero_adsorption_ring_opening_rate(const ArrheniusParameters& arrhenius,
                                                 const User2State& state, const User2Factors& factors) {
    const double scale = log_scale(state, factors);
    positive(state.hydrogen_mole_fraction, "Hydrogen fraction for the validated irreversible opening branch");
    const double log_k = log_forward_constant(arrhenius, state.temperature_K);
    const double minus_infinity = -std::numeric_limits<double>::infinity();
    if (scale == minus_infinity) return {};
    const double forward = state.naphthene_mole_fraction == 0 ? minus_infinity
        : scale + log_k + std::log(state.naphthene_mole_fraction);
    return rate_contributions_from_logs(forward, minus_infinity);
}

} // namespace ccr

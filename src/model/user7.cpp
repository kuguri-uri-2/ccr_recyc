#include "user7.hpp"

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

User7Rate user7_zero_adsorption_rate(const ArrheniusParameters& arrhenius,
                                    const User7State& state, const User7Factors& factors) {
    positive(state.pressure_Pa, "Absolute pressure");
    positive(state.particle_density_kg_m3, "Catalyst particle density");
    positive(factors.reference_pressure_Pa, "Reference pressure");
    nonnegative(state.aromatic_mole_fraction, "Aromatic mole fraction");
    positive(state.paraffin_mole_fraction, "Paraffin fraction for the verified USER7 branch");
    if (state.aromatic_mole_fraction + state.paraffin_mole_fraction > 1 + 1e-12) throw std::invalid_argument("USER7 mole fractions exceed unity.");
    if (!std::isfinite(state.void_fraction) || state.void_fraction < 0 || state.void_fraction >= 1) throw std::invalid_argument("Void fraction must be in [0,1).");
    if (!std::isfinite(factors.pressure_exponent)) throw std::invalid_argument("Pressure exponent must be finite.");
    const double activities[] = {factors.global_activity, factors.catalyst_activity, factors.acid_activity,
                                 factors.polymerization_activity, factors.activity_distribution};
    for (const double activity : activities) nonnegative(activity, "Activity factor");
    const double log_k = log_forward_constant(arrhenius, state.temperature_K);
    for (const double activity : activities) if (activity == 0) return {};
    if (state.aromatic_mole_fraction == 0) return {};
    double scale = std::log(state.particle_density_kg_m3) + std::log1p(-state.void_fraction) - std::log(3600.0)
                 + factors.pressure_exponent * (std::log(state.pressure_Pa) - std::log(factors.reference_pressure_Pa));
    for (const double activity : activities) scale += std::log(activity);
    if (!std::isfinite(scale)) throw std::overflow_error("Invalid USER7 scaling factor.");
    return rate_contributions_from_logs(scale + log_k + std::log(state.aromatic_mole_fraction),
                                        -std::numeric_limits<double>::infinity());
}

} // namespace ccr

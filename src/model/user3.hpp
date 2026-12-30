#pragma once

#include "kinetics.hpp"
#include "rate.hpp"

namespace ccr {

struct User3State {
    double temperature_K = 0;
    double pressure_Pa = 0;
    double five_membered_mole_fraction = 0;
    double six_membered_mole_fraction = 0;
    double particle_density_kg_m3 = 0;
    double void_fraction = 0;
};

struct User3Factors {
    double reference_pressure_Pa = 98093;
    double pressure_exponent = -0.70;
    double global_activity = 1;
    double catalyst_activity = 1;
    double ring_expansion_activity = 1;
    double activity_distribution = 1;
};

using User3Rate = RateContributions;

// Inferred zero-adsorption branch: 5Nn <=> 6Nn, n=6..11.
// Bulk-density and hour-to-second conversion are already included.
// The function does not read HYSYS data; a negative net rate is permitted.
User3Rate user3_zero_adsorption_rate(const ArrheniusParameters& arrhenius,
                                    const EquilibriumParameters& equilibrium,
                                    const User3State& state, const User3Factors& factors);

} // namespace ccr

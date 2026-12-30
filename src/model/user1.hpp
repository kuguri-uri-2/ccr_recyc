#pragma once

#include "kinetics.hpp"
#include "rate.hpp"

namespace ccr {

struct User1State {
    double temperature_K = 0;
    double pressure_Pa = 0;
    double reactant_mole_fraction = 0;
    double product_mole_fraction = 0;
    double particle_density_kg_m3 = 0;
    double void_fraction = 0;
};

struct User1Factors {
    double reference_pressure_Pa = 98093;
    double pressure_exponent = 0.37;
    double global_activity = 1;
    double catalyst_activity = 1;
    double acid_activity = 1;
    double isomer_family_activity = 1;
    double activity_distribution = 1;
};

// Zero-acid-adsorption branch, validated against the supplied three-regime snapshots.
// The hour-based catalyst-mass expression is converted to kmol/(m3 bed * s).
// The function computes both directions and permits a negative net rate.
using User1Rate = RateContributions;

User1Rate user1_zero_adsorption_rate(const ArrheniusParameters& arrhenius,
                                    const EquilibriumParameters& equilibrium,
                                    const User1State& state, const User1Factors& factors);

} // namespace ccr

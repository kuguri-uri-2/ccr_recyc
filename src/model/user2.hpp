#pragma once

#include "kinetics.hpp"
#include "rate.hpp"

namespace ccr {

struct User2State {
    double temperature_K = 0;
    double pressure_Pa = 0;
    double paraffin_mole_fraction = 0;
    double naphthene_mole_fraction = 0;
    double hydrogen_mole_fraction = 0;
    double particle_density_kg_m3 = 0;
    double void_fraction = 0;
};

struct User2Factors {
    double reference_pressure_Pa = 98093;
    double pressure_exponent = -0.70;
    double global_activity = 1;
    double catalyst_activity = 1;
    double ring_closure_activity = 1;
    double activity_distribution = 1;
};

using User2Rate = RateContributions;

// Zero-adsorption source branch: P <=> N + H2.
User2Rate user2_zero_adsorption_ring_closure_rate(const ArrheniusParameters& arrhenius,
                                                 const EquilibriumParameters& equilibrium,
                                                 const User2State& state, const User2Factors& factors);

// Separate irreversible source branch: 6N6 + H2 => NP6.
// The observed source rate is first order in naphthene, with no extra H2
// multiplier in the validated hydrogen-rich domain. No reverse term is added.
User2Rate user2_zero_adsorption_ring_opening_rate(const ArrheniusParameters& arrhenius,
                                                 const User2State& state, const User2Factors& factors);

} // namespace ccr

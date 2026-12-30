#pragma once

#include "kinetics.hpp"
#include "rate.hpp"

namespace ccr {

struct User4State {
    double temperature_K = 0;
    double pressure_Pa = 0;
    double naphthene_mole_fraction = 0;
    double aromatic_mole_fraction = 0;
    double hydrogen_mole_fraction = 0;
    double particle_density_kg_m3 = 0;
    double void_fraction = 0;
};

struct User4Factors {
    double reference_pressure_Pa = 98093;
    double pressure_exponent = 0.02;
    double global_activity = 1;
    double catalyst_activity = 1;
    double metal_activity = 1;
    double dehydrogenation_activity = 1;
    double activity_distribution = 1;
};

using User4Rate = RateContributions;

// Inferred zero-adsorption branch: N <=> A + 3 H2.
// Both density/time conversion and activities are already included.
// The reverse contribution uses y_A*y_H2^3/Keq, without an extra (P/Pref)^3.
User4Rate user4_zero_adsorption_rate(const ArrheniusParameters& arrhenius,
                                    const EquilibriumParameters& equilibrium,
                                    const User4State& state, const User4Factors& factors);

} // namespace ccr

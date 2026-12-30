#pragma once

#include "kinetics.hpp"
#include "rate.hpp"

namespace ccr {

struct User7State {
    double temperature_K = 0;
    double pressure_Pa = 0;
    double aromatic_mole_fraction = 0;
    // Co-reactant/domain input. No explicit paraffin multiplier in the
    // inferred zero-adsorption branch; zero paraffin is not extrapolated.
    double paraffin_mole_fraction = 0;
    double particle_density_kg_m3 = 0;
    double void_fraction = 0;
};

struct User7Factors {
    double reference_pressure_Pa = 98093;
    double pressure_exponent = -0.70;
    double global_activity = 1;
    double catalyst_activity = 1;
    double acid_activity = 1;
    double polymerization_activity = 1;
    double activity_distribution = 1;
};

using User7Rate = RateContributions;

// Inferred irreversible branch: aromatic + paraffin => heavier aromatic + H2.
// Returns scale*k*y_aromatic. Density/time conversion and activities included.
User7Rate user7_zero_adsorption_rate(const ArrheniusParameters& arrhenius,
                                    const User7State& state, const User7Factors& factors);

} // namespace ccr

#pragma once

#include "kinetics.hpp"
#include "rate.hpp"

namespace ccr {

struct User6State {
    double temperature_K = 0;
    double pressure_Pa = 0;
    double hydrocarbon_mole_fraction = 0;
    // Domain check only in the zero-adsorption branch; H2 is still consumed.
    double hydrogen_mole_fraction = 0;
    double particle_density_kg_m3 = 0;
    double void_fraction = 0;
};

struct User6Factors {
    double reference_pressure_Pa = 98093;
    double pressure_exponent = 0.5;
    double global_activity = 1;
    double catalyst_activity = 1;
    double acid_activity = 1;
    // HYDCRAC_ACT for *HYDROC, HYDCRACDE_ACT for *HYDROCDE.
    double pathway_activity = 1;
    double activity_distribution = 1;
};

using User6Rate = RateContributions;

// Inferred irreversible zero-adsorption rate: scale*k*yHC.
// No extra H2 factor; rejects zero H2, outside the verified hydrogen-rich domain.
// Density/time conversion is included. products.hpp distributes the total rate.
User6Rate user6_zero_adsorption_rate(const ArrheniusParameters& arrhenius,
                                    const User6State& state, const User6Factors& factors);

} // namespace ccr

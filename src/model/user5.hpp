#pragma once

#include "kinetics.hpp"
#include "rate.hpp"

namespace ccr {

struct User5State {
    double temperature_K = 0;
    double pressure_Pa = 0;
    double hydrocarbon_mole_fraction = 0;
    double hydrogen_mole_fraction = 0;
    double particle_density_kg_m3 = 0;
    double void_fraction = 0;
};

struct User5Factors {
    double reference_pressure_Pa = 98093;
    double pressure_exponent = 0.433;
    double global_activity = 1;
    double catalyst_activity = 1;
    double metal_activity = 1;
    // HYDGENOL_ACT for *HYDGENOL, HYDGENOLDE_ACT for *HYDROGDE.
    double pathway_activity = 1;
    double activity_distribution = 1;
};

using User5Rate = RateContributions;

// Inferred zero-adsorption irreversible branch: HC + H2 => one product group.
// Density/time conversion included; alternative group weights are applied once
// by products.hpp, after this total rate is calculated.
User5Rate user5_zero_adsorption_rate(const ArrheniusParameters& arrhenius,
                                    const User5State& state, const User5Factors& factors);

} // namespace ccr

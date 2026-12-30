#pragma once
#include "kinetics.hpp"
#include <array>
#include <map>
#include <string>
#include <vector>
namespace ccr {
struct CokeComponent {
    std::string name;
    double carbon, hydrogen, mole_fraction, coking_weight;
    bool consumed;
};
struct CokeState {
    double temperature_K, pressure_Pa, hydrogen_mole_fraction;
    std::vector<CokeComponent> c6plus;
};
struct CokeFactors {
    double particle_density=560, void_fraction=0.6, reference_pressure=98093;
    double base_h2hc=3, pressure_exponent=-0.5, hydrogen_exponent=-1.5;
    double coke_carbon=35.4, coke_hydrogen=33.9;
    // GLOBAL_ACTIVITY, COKGENRXACT, COKPRECFACT, GENCOKEACT, COKRXMULT, family.
    std::array<double,6> activities{1,1,1,1,1,1};
};
struct CokeResult {
    double rate=0, pool=0, h2hc=0, coke_coefficient=0, hydrogen_coefficient=0;
    std::map<std::string,double> sources;
};
// Current EXT1 branch: each selected reactant has coefficient exactly one.
// All C6+ fractions are required for H2/HC. No clipping or normalization.
CokeResult coke_rate(const ArrheniusParameters&,const CokeState&,const CokeFactors&);
// Algebraic continuation for bounded signed heavy-lump traces only. This is
// not a physical negative composition; ordinary coke_rate remains strict.
CokeResult coke_rate_signed_traces(const ArrheniusParameters&,const CokeState&,const CokeFactors&,double fraction_limit);
// Shares family consumption according to available weighted mole fractions.
CokeResult coke_rate_weighted(const ArrheniusParameters&,const CokeState&,const CokeFactors&,double fraction_limit);
double site_activity(double coc_wt_percent,const std::array<double,5>& coefficients,double base=1,double multiplier=1);
std::vector<double> steady_coc(const std::vector<double>& coke_kg_h,double catalyst_kg_h,double regenerated_coc_percent=0);
} // namespace ccr

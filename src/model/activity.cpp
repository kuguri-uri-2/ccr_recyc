#include "simulation/section.hpp"
#include "coke.hpp"
#include <cmath>

namespace ccr {
SiteActivities SiteActivityLaw::evaluate(double coc) const {
    return {site_activity(coc,acid_coefficients,acid_base),site_activity(coc,metal_coefficients,metal_base,metal_multiplier)};
}
BedActivityProfile SectionSettings::ActivityDistribution::at_coke(double coke) const {
    if(coke_response==0) return {minimum_activity,0,exponent};
    const double intercept=minimum_activity*(1+coke_response*std::exp(-coke));
    const double coefficient=(1-intercept)*coke_response*exponent*std::exp(exponent);
    return {intercept,coefficient,exponent};
}
}

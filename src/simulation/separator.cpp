#include "separator.hpp"
#include "model/srk.hpp"
#include "solvers/flash.hpp"
#include <numeric>

namespace ccr {
SeparatorPhases flash_srk(const std::vector<CriticalProperties>& properties, const std::vector<double>& flows,
                          double temperature_K, double pressure_Pa, double efficiency, const std::vector<double>& kij) {
    const auto model = detail::make_srk_flash_parameters(properties, flows, temperature_K, pressure_Pa, efficiency, kij);
    return detail::solve_srk_flash(model, flows, efficiency);
}

double srk_liquid_volume_flow(const std::vector<CriticalProperties>& properties,const std::vector<double>& flows,
        double temperature_K,double pressure_Pa) {
    const auto phase=flash_srk(properties,flows,temperature_K,pressure_Pa);
    const double liquid=std::accumulate(phase.liquid_kmol_s.begin(),phase.liquid_kmol_s.end(),0.0);
    if(liquid==0) return 0;
    double mean_sqrt_a=0,mean_b=0;
    for(std::size_t i=0;i<properties.size();++i) {
        const auto& p=properties[i];
        const auto [sqrt_a,b]=detail::component_srk(p,temperature_K/p.temperature_K,pressure_Pa/p.pressure_Pa);
        const double fraction=phase.liquid_kmol_s[i]/liquid;
        mean_sqrt_a+=fraction*sqrt_a;
        mean_b+=fraction*b;
    }
    constexpr double R=8314.46261815324;
    return liquid*detail::srk_compressibility(mean_sqrt_a*mean_sqrt_a,mean_b,false)*R*temperature_K/pressure_Pa;
}

} // namespace ccr

#include "psep.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace ccr {
std::vector<double> PsepModel::prepare_effluent(const std::vector<double>& hot_kmol_s, double mean_last_bed_K,
                                               const RecycleSettings::Isomerization& law) const {
    std::vector<double> flows(species.size());
    for (std::size_t i = 0; i < hot_kmol_s.size(); ++i)
        if (hot_outlet_indices[i] < flows.size()) flows[hot_outlet_indices[i]] = hot_kmol_s[i];
    if(law.changed_A8_factors) {
        const auto a8=std::find(species.begin(),species.end(),"A8");
        if(a8!=species.end()&&flows[a8-species.begin()]>0)
            throw std::runtime_error("Changed ethylbenzene/xylene factors require an A8 isomer split for this effluent.");
    }
    for (std::size_t i = 0; i < normal_and_iso.size(); ++i) {
        const auto [normal, iso] = normal_and_iso[i];
        const double log_k = law.c4_and_c5_intercepts[i] + law.c4_and_c5_slopes[i] * std::log(mean_last_bed_K);
        flows[iso] = flows[normal] / (1 + std::exp(-log_k));
        flows[normal] -= flows[iso];
    }
    for (const auto& reaction : olefin_reactions) {
        const double converted = flows[reaction.paraffin] * law.olefin_fractions[reaction.factor];
        flows[reaction.paraffin] -= converted;
        flows[reaction.olefin] += converted;
        flows[hydrogen] += converted;
    }
    return flows;
}

std::vector<double> PsepModel::map_recycle(const std::vector<double>& gas_kmol_s,
                                          const std::vector<double>& lump_molecular_weights) const {
    std::vector<double> lumps(lump_molecular_weights.size());
    for (std::size_t i = 0; i < gas_kmol_s.size(); ++i) {
        const auto lump = recycle_lumps[i];
        lumps[lump] += gas_kmol_s[i] * molecular_weights[i] / lump_molecular_weights[lump];
    }
    return lumps;
}

} // namespace ccr

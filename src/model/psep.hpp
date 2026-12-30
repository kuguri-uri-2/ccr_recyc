#pragma once

#include "simulation/section.hpp"
#include "simulation/separator.hpp"

namespace ccr {

struct PsepModel {
    std::vector<std::string> species;
    std::vector<CriticalProperties> properties;
    std::vector<double> molecular_weights, kij;
    std::vector<std::array<double, 2>> atoms;
    std::vector<std::size_t> hot_outlet_indices, recycle_lumps;
    std::size_t hydrogen;
    std::array<std::array<std::size_t, 2>, 2> normal_and_iso;
    struct OlefinReaction { std::size_t paraffin, olefin, factor; };
    std::vector<OlefinReaction> olefin_reactions;

    std::vector<double> prepare_effluent(const std::vector<double>& hot_kmol_s, double mean_last_bed_K,
                                         const RecycleSettings::Isomerization&) const;
    std::vector<double> map_recycle(const std::vector<double>& gas_kmol_s,
                                    const std::vector<double>& lump_molecular_weights) const;
};

inline constexpr int srkkij_element_count = 5;
std::filesystem::path srkkij_element_path(const std::filesystem::path& directory, int element);
PsepModel load_psep_model(const Network&, const std::filesystem::path& components,
                         const std::filesystem::path& interactions_directory);

} // namespace ccr

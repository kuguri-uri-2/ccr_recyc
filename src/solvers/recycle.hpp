#pragma once
#include "simulation/recycle.hpp"

namespace ccr::detail {

struct RecyclePass {
    double target_pressure_Pa;
    double available_h2_kmol_s;
    double gas_total_kmol_s;
};

using EvaluateRecyclePass = std::function<std::optional<RecyclePass>(double bed_pressure_Pa)>;
using SaveRecycleEstimate = std::function<void(double bed_pressure_Pa, const std::vector<double>& flows)>;

bool iterate_recycle(const RecycleSettings&, std::size_t hydrogen_index, double& bed_pressure_Pa,
    RecycleResult&, const EvaluateRecyclePass&, const RecycleProgress&, const SaveRecycleEstimate&);
}

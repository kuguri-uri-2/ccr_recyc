#include "recycle.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

namespace ccr::detail {
namespace {

bool positive(double x) { return std::isfinite(x) && x > 0; }
bool nonnegative(double x) { return std::isfinite(x) && x >= 0; }

double total(const std::vector<double>& flows) {
    return std::accumulate(flows.begin(), flows.end(), 0.0);
}

double relaxed_update(double previous_in, double previous_out, double current_in, double current_out) {
    if (std::abs(current_in - previous_in) <= 1e-12 * std::max(current_in, previous_in))
        return current_out;
    // Bounded Wegstein step. Convergence is always checked on the actual
    // mixer/section/separator pass, before choosing a new estimate.
    const double slope = std::clamp((current_out - previous_out) / (current_in - previous_in), -0.5, 0.5);
    const double estimate = current_out + (current_out - current_in) * slope / (1 - slope);
    return nonnegative(estimate) ? estimate : current_out;
}

} // namespace

bool iterate_recycle(const RecycleSettings& spec, std::size_t h2, double& bed_pressure,
                     RecycleResult& result, const EvaluateRecyclePass& evaluate,
                     const RecycleProgress& progress, const SaveRecycleEstimate& remember_start) {
    std::vector<double> previous_recycle_in, previous_recycle_out;
    double previous_pressure_in = bed_pressure, previous_pressure_out = bed_pressure;
// начинаем крутить циклы пока не найдём решение или не достигнем лимита итераций    
    for (std::size_t iteration = 0; iteration < spec.max_iterations; ++iteration) {
        const auto pass = evaluate(bed_pressure);
        if (!pass) return false;
        const double target_pressure = pass->target_pressure_Pa;
        double flow_residual = 0, scaled_residual = 0;
        for (std::size_t i = 0; i < result.assumed_kmol_s.size(); ++i) {
            const double assumed = result.assumed_kmol_s[i] * 3600;
            const double calculated = result.recycle_kmol_s[i] * 3600;
            const double error = std::abs(calculated - assumed);
            const double tolerance = spec.flow_absolute_tolerance_kmol_h +
                spec.flow_relative_tolerance * std::max(assumed, calculated);
            flow_residual = std::max(flow_residual, error);
            scaled_residual = std::max(scaled_residual, error / tolerance);
        }
        const double pressure_residual = target_pressure - bed_pressure;
        const double hydrogen_fraction = pass->gas_total_kmol_s > 0
            ? pass->available_h2_kmol_s / pass->gas_total_kmol_s : 0;
        result.iterations.push_back({bed_pressure, pressure_residual, total(result.assumed_kmol_s) * 3600,
            total(result.recycle_kmol_s) * 3600, flow_residual, scaled_residual, hydrogen_fraction});
        if (progress) progress(iteration + 1, result.iterations.back());

        if (scaled_residual <= 1 && std::abs(pressure_residual) <= spec.pressure_tolerance_Pa) {
            if (pass->available_h2_kmol_s < result.target_hydrogen_kmol_s) {
                result.stop_reason = "insufficient_separator_hydrogen";
                return false;
            }
            result.stop_reason = "completed";
            remember_start(bed_pressure,result.recycle_kmol_s);
            return true;
        }
        if (result.recycle_kmol_s[h2] == 0 && result.fresh_kmol_s[h2] == 0) {
            result.stop_reason = "no_hydrogen_in_separator_gas";
            return false;
        }
        auto next_guess = result.recycle_kmol_s;
        double next_pressure = target_pressure;
        if (iteration > 0) {
            for (std::size_t i = 0; i < next_guess.size(); ++i)
                next_guess[i] = relaxed_update(previous_recycle_in[i], previous_recycle_out[i],
                    result.assumed_kmol_s[i], result.recycle_kmol_s[i]);
            next_pressure = relaxed_update(previous_pressure_in, previous_pressure_out, bed_pressure, target_pressure);
        }
        if (iteration + 1 == spec.max_iterations) {
            result.stop_reason = "recycle_iteration_limit";
            remember_start(positive(next_pressure)?next_pressure:target_pressure,next_guess);
            return false;
        }
        previous_recycle_in = std::move(result.assumed_kmol_s);
        previous_recycle_out = result.recycle_kmol_s;
        previous_pressure_in = bed_pressure;
        previous_pressure_out = target_pressure;
        result.assumed_kmol_s = std::move(next_guess);
        bed_pressure = next_pressure;
    }
    return false;
}
} // namespace ccr::detail

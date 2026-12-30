#include "flash.hpp"
#include "model/srk.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace ccr::detail {
namespace {
double vapor_fraction(const std::vector<double>& z, const std::vector<double>& k) {
    const auto residual = [&](double beta) { return rachford_rice_residual(z, k, beta); };
    if (residual(0) <= 0) return 0;
    if (residual(1) >= 0) return 1;
    double low = 0, high = 1;
    for (int step = 0; step < 55; ++step) {
        const double mid = (low + high) / 2;
        if (residual(mid) > 0) low = mid;
        else high = mid;
    }
    return (low + high) / 2;
}

}

SeparatorPhases solve_srk_flash(const SrkFlashParameters& model, const std::vector<double>& flows,
                                double efficiency) {
    const auto& z = model.z;
    auto k = model.initial_k;
    const auto count = z.size();
    std::vector<double> liquid(count), vapor(count), next_log_k(count);
    const double initial_beta = vapor_fraction(z, k);
    for (int step = 0; step < 150; ++step) {
        double beta = vapor_fraction(z, k);
        srk_phase_compositions(z, k, beta, liquid, vapor);
        const auto phi_l = srk_log_fugacity(liquid, model.sqrt_a, model.b, model.cross_a, false);
        const auto phi_v = srk_log_fugacity(vapor, model.sqrt_a, model.b, model.cross_a, true);
        double residual = 0, phase_difference = 0;
        for (std::size_t i = 0; i < count; ++i) {
            const double log_k = phi_l[i] - phi_v[i];
            if (!std::isfinite(log_k)) throw std::runtime_error("Nonfinite separator equilibrium ratio.");
            next_log_k[i] = murphree_log_ratio(log_k, efficiency);
            if (z[i] > 0) {
                residual = std::max(residual, std::abs(next_log_k[i] - std::log(k[i])));
                phase_difference = std::max(phase_difference, std::abs(log_k));
            }
        }
        // The liquid fugacity near Z = B is sensitive to rounding of the cubic root.
        if (residual < 1e-8) {
            // Coincident roots cannot classify a phase by RR roundoff.
            if (phase_difference < 1e-7) {
                if (initial_beta > 0 && initial_beta < 1)
                    throw std::runtime_error("Separator flash converged to identical trial phases.");
                beta = initial_beta;
            }
            return srk_phase_flows(flows, k, beta);
        }
        for (std::size_t i = 0; i < count; ++i) {
            k[i] = std::exp(next_log_k[i]);
            if (!std::isfinite(k[i]) || k[i] <= 0) throw std::runtime_error("Separator equilibrium ratio outside numeric range.");
        }
    }
    throw std::runtime_error("Separator SRK flash did not converge.");
}

}

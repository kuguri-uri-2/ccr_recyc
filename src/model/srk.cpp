#include "srk.hpp"
#include "solvers/compressibility.hpp"
#include <cmath>
#include <numeric>
#include <stdexcept>

namespace ccr::detail {
namespace {
bool positive(double x) { return std::isfinite(x) && x > 0; }

}

bool valid_critical_properties(const CriticalProperties& p) {
    return positive(p.temperature_K) && positive(p.pressure_Pa) && std::isfinite(p.acentricity);
}

std::pair<double,double> component_srk(const CriticalProperties& p,double tr,double pr,bool aspen) {
    if (p.hydrogen_srk_correction) {
        // Graboski–Daubert uses effective SRK constants for hydrogen.
        // The tabulated critical constants still initialize the Wilson K values.
        tr *= p.temperature_K / 41.67;
        pr *= p.pressure_Pa / 2103000;
        const double alpha = 1.202 * std::exp(-0.30228 * tr);
        return {std::sqrt(0.42748 * pr * alpha) / tr, 0.08664 * pr / tr};
    }
    const double m=aspen?0.48508+p.acentricity*(1.55171-0.15613*p.acentricity)
                        :0.480+p.acentricity*(1.574-0.176*p.acentricity);
    return {std::sqrt(0.42748*pr)*std::abs(1+m*(1-std::sqrt(tr)))/tr,0.08664*pr/tr};
}

void normalize(std::vector<double>& fractions) {
    const double sum = std::accumulate(fractions.begin(), fractions.end(), 0.0);
    for (double& value : fractions) value /= sum;
}

double rachford_rice_residual(const std::vector<double>& z, const std::vector<double>& k, double beta) {
    double sum = 0;
    for (std::size_t i = 0; i < z.size(); ++i)
        sum += z[i] * (k[i] - 1) / ((1 - beta) + beta * k[i]);
    return sum;
}

double srk_compressibility(double a, double b, bool vapor) {
    // SRK cubic: Z^3 - Z^2 + (A-B-B^2)Z - AB = 0.
    return solve_compressibility_cubic(a - b - b * b, a * b, b, vapor);
}

std::vector<double> srk_log_fugacity(const std::vector<double>& x, const std::vector<double>& sqrt_a,
                                 const std::vector<double>& b, const std::vector<double>& cross_a, bool vapor) {
    std::vector<double> attraction_sum(x.size());
    double mean_a;
    if (cross_a.empty()) {
        const double mean_sqrt_a = std::inner_product(x.begin(), x.end(), sqrt_a.begin(), 0.0);
        for (std::size_t i = 0; i < x.size(); ++i) attraction_sum[i] = sqrt_a[i] * mean_sqrt_a;
        mean_a = mean_sqrt_a * mean_sqrt_a;
    } else {
        for (std::size_t i = 0; i < x.size(); ++i)
            attraction_sum[i] = std::inner_product(x.begin(), x.end(), cross_a.begin() + i * x.size(), 0.0);
        mean_a = std::inner_product(x.begin(), x.end(), attraction_sum.begin(), 0.0);
    }
    const double mean_b = std::inner_product(x.begin(), x.end(), b.begin(), 0.0);
    const double z = srk_compressibility(mean_a, mean_b, vapor);
    const double common = -std::log(z - mean_b);
    const double attraction = std::log1p(mean_b / z) / mean_b;
    std::vector<double> phi(x.size());
    for (std::size_t i = 0; i < x.size(); ++i) {
        const double size = b[i] / mean_b;
        phi[i] = size * (z - 1) + common - attraction * (2 * attraction_sum[i] - mean_a * size);
    }
    return phi;
}

// K_eff = 1 + efficiency * (K_equilibrium - 1).
double murphree_log_ratio(double log_equilibrium_k, double efficiency) {
    if (efficiency == 1) return log_equilibrium_k;
    if (log_equilibrium_k > 0)
        return log_equilibrium_k + std::log(efficiency + (1 - efficiency) * std::exp(-log_equilibrium_k));
    return std::log1p(efficiency * std::expm1(log_equilibrium_k));
}

SrkFlashParameters make_srk_flash_parameters(const std::vector<CriticalProperties>& properties,
        const std::vector<double>& flows, double temperature_K, double pressure_Pa, double efficiency,
        const std::vector<double>& kij) {
    const std::size_t count = flows.size();
    const double total = std::accumulate(flows.begin(), flows.end(), 0.0);
    if (properties.size() != count || !positive(total) || !positive(temperature_K) || !positive(pressure_Pa))
        throw std::invalid_argument("Invalid separator conditions or flows.");
    if (!positive(efficiency) || efficiency > 1)
        throw std::invalid_argument("Murphree efficiency must be in (0, 1].");
    if (!kij.empty() && kij.size() != count * count)
        throw std::invalid_argument("Invalid SRK interaction matrix size.");
    auto z = flows;
    std::vector<double> sqrt_a(count), b(count), k(count);
    for (std::size_t i = 0; i < count; ++i) {
        const auto& p = properties[i];
        if (!valid_critical_properties(p) || !std::isfinite(flows[i]) || flows[i] < 0)
            throw std::invalid_argument("Invalid component data for separator flash.");
        z[i] /= total;
        const double tr = temperature_K / p.temperature_K;
        const double pr = pressure_Pa / p.pressure_Pa;
        const auto parameters = component_srk(p,tr,pr,!kij.empty());
        sqrt_a[i] = parameters.first;
        b[i] = parameters.second;
        const double log_wilson_k = std::log(1 / pr) + 5.373 * (1 + p.acentricity) * (1 - 1 / tr);
        k[i] = std::exp(murphree_log_ratio(log_wilson_k, efficiency));
        if (!positive(k[i])) throw std::runtime_error("Wilson initialization outside separator flash range.");
    }

    std::vector<double> cross_a(kij.size());
    if (!cross_a.empty()) {
        for (std::size_t i = 0; i < count; ++i)
            for (std::size_t j = 0; j < count; ++j)
                cross_a[i * count + j] = sqrt_a[i] * sqrt_a[j] * (1 - kij[i * count + j]);
    }
    return {std::move(z), std::move(sqrt_a), std::move(b), std::move(cross_a), std::move(k)};
}

void srk_phase_compositions(const std::vector<double>& z, const std::vector<double>& k, double beta,
                            std::vector<double>& liquid, std::vector<double>& vapor) {
    for (std::size_t i = 0; i < z.size(); ++i) {
        liquid[i] = z[i] / ((1 - beta) + beta * k[i]);
        vapor[i] = k[i] * liquid[i];
    }
    // Also evaluate the incipient phase when the RR root is at an endpoint.
    normalize(liquid);
    normalize(vapor);
}

SeparatorPhases srk_phase_flows(const std::vector<double>& flows, const std::vector<double>& k, double beta) {
    const auto count = flows.size();
    SeparatorPhases result{std::vector<double>(count), std::vector<double>(count)};
    for (std::size_t i = 0; i < count; ++i) {
        result.vapor_kmol_s[i] = flows[i] * (beta * k[i] / ((1 - beta) + beta * k[i]));
        result.liquid_kmol_s[i] = flows[i] - result.vapor_kmol_s[i];
    }
    return result;
}
}

#include "rate.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>

namespace ccr {
namespace {

double exp_checked(double logarithm) {
    if (logarithm == -std::numeric_limits<double>::infinity()) return 0;
    if (!std::isfinite(logarithm)) throw std::overflow_error("Invalid logarithmic rate contribution.");
    const double result = std::exp(logarithm);
    if (!std::isfinite(result)) throw std::overflow_error("Rate contribution overflow.");
    return result;
}

} // namespace

RateContributions rate_contributions_from_logs(double log_forward, double log_reverse) {
    RateContributions rate;
    rate.forward_kmol_m3_bed_s = exp_checked(log_forward);
    rate.reverse_kmol_m3_bed_s = exp_checked(log_reverse);
    rate.gross_kmol_m3_bed_s = rate.forward_kmol_m3_bed_s + rate.reverse_kmol_m3_bed_s;
    if (!std::isfinite(rate.gross_kmol_m3_bed_s)) throw std::overflow_error("Gross rate overflow.");
    if (log_forward == log_reverse) rate.net_kmol_m3_bed_s = 0;
    else if (log_forward > log_reverse) {
        rate.net_kmol_m3_bed_s = rate.forward_kmol_m3_bed_s * (-std::expm1(log_reverse - log_forward));
    } else {
        rate.net_kmol_m3_bed_s = rate.reverse_kmol_m3_bed_s * std::expm1(log_forward - log_reverse);
    }
    return rate;
}

} // namespace ccr

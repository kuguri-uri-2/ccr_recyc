#pragma once

namespace ccr {

struct RateContributions {
    double forward_kmol_m3_bed_s = 0;
    double reverse_kmol_m3_bed_s = 0;
    double net_kmol_m3_bed_s = 0;
    double gross_kmol_m3_bed_s = 0;
};

// Natural logarithms of nonnegative contributions; -infinity denotes zero.
RateContributions rate_contributions_from_logs(double log_forward, double log_reverse);

} // namespace ccr

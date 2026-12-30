#pragma once

#include "io/network.hpp"

#include <cstddef>
#include <map>
#include <string>
#include <vector>

namespace ccr {

struct SelectivityImport {
    std::vector<double> fractions;
    std::size_t negative_roundoff_values = 0;
    double raw_sum = 0;
    double max_absolute_change = 0;
};

// Explicit, bounded import policy for active selectivity parameters only.
// Raw values must be finite, >= -1e-12 and sum to 1 within 1e-12.
// The caller must retain/report raw values and the returned corrections.
// This policy must never be applied to stream mole fractions or RATE targets.
SelectivityImport import_selectivity_roundoff(const std::vector<double>& raw);

// Strict physical API: no clipping or normalization; all weights >= 0, sum=1
// within 1e-12. Repeated products retain their stoichiometric multiplicity.
std::map<std::string, double> product_coefficients(const Reaction& reaction, const std::vector<double>& fractions);
std::map<std::string, double> component_source_terms(const Reaction& reaction, const std::vector<double>& fractions,
                                                      double rate_kmol_m3_bed_s);

} // namespace ccr

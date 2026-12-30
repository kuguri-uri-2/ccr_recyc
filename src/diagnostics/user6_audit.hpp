#pragma once

#include "io/network.hpp"
#include "io/snapshot.hpp"

#include <cstddef>
#include <map>
#include <ostream>
#include <string>

namespace ccr {

struct User6AuditSummary {
    std::size_t reactions = 0, grouped_reactions = 0, simple_reactions = 0;
    std::size_t balanced_channels = 0, candidates = 0, checks = 0, source_term_evaluations = 0;
    std::size_t excluded_invalid_states = 0, negative_reference_rates = 0, mismatches = 0;
    std::size_t product_coefficient_checks = 0, product_coefficient_mismatches = 0;
    std::size_t selectivity_parameter_values = 0, negative_selectivity_roundoff_values = 0;
    double max_absolute_error = 0, max_net_relative_error = 0, max_gross_relative_error = 0;
    double max_absolute_negative_reference_rate = 0, max_product_coefficient_error = 0;
    double max_selectivity_import_change = 0, max_exported_inverse_adsorption_residual = 0;
    std::map<std::string, std::size_t> checks_by_reaction;
    std::map<std::string, std::size_t> exclusions_by_reaction;
};

User6AuditSummary audit_user6_snapshot(const Network& network, const Snapshot& snapshot, std::ostream& report);

} // namespace ccr

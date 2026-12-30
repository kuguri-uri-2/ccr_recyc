#pragma once

#include "io/network.hpp"
#include "io/snapshot.hpp"

#include <cstddef>
#include <map>
#include <ostream>
#include <string>

namespace ccr {

struct User7AuditSummary {
    std::size_t reactions = 0, balanced_channels = 0, candidates = 0, checks = 0, source_term_evaluations = 0;
    std::size_t excluded_invalid_states = 0, negative_reference_rates = 0, mismatches = 0;
    double max_absolute_error = 0, max_net_relative_error = 0, max_gross_relative_error = 0;
    double max_exported_inverse_adsorption_residual = 0;
    std::map<std::string, std::size_t> checks_by_reaction;
    std::map<std::string, std::size_t> exclusions_by_reaction;
};

User7AuditSummary audit_user7_snapshot(const Network& network, const Snapshot& snapshot, std::ostream& report);

} // namespace ccr

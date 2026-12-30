#pragma once

#include "io/network.hpp"
#include "io/snapshot.hpp"

#include <cstddef>
#include <ostream>

namespace ccr {

struct User1AuditSummary {
    std::size_t checks = 0;
    std::size_t negative_reference_rates = 0;
    std::size_t mismatches = 0;
    double max_absolute_error = 0;
    double max_net_relative_error = 0;
    double max_gross_relative_error = 0;
    double max_exported_inverse_adsorption_residual = 0;
};

User1AuditSummary audit_user1_snapshot(const Network& network, const Snapshot& snapshot, std::ostream& report);

} // namespace ccr

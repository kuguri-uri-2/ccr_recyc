#pragma once

#include "io/network.hpp"
#include "io/snapshot.hpp"

#include <cstddef>
#include <ostream>

namespace ccr {

struct KineticsAuditSummary {
    std::size_t forward_checks = 0;
    std::size_t equilibrium_checks = 0;
    std::size_t near_zero_differences = 0;
    std::size_t mismatches = 0;
};

KineticsAuditSummary audit_kinetic_snapshot(const Network& network,
                                           const Snapshot& snapshot, std::ostream& report);

} // namespace ccr

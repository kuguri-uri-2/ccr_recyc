#pragma once

#include "io/network.hpp"
#include "io/snapshot.hpp"

#include <cstddef>
#include <map>
#include <ostream>
#include <string>

namespace ccr {

struct User2AuditSummary {
    std::size_t reversible_reactions = 0;
    std::size_t irreversible_reactions = 0;
    std::size_t candidates = 0;
    std::size_t checks = 0;
    std::size_t excluded_invalid_states = 0;
    std::size_t irreversible_checks = 0;
    std::size_t negative_reference_rates = 0;
    std::size_t mismatches = 0;
    double max_absolute_error = 0;
    double max_net_relative_error = 0;
    double max_gross_relative_error = 0;
    double max_exported_inverse_adsorption_residual = 0;
    std::map<std::string, std::size_t> checks_by_reaction;
    std::map<std::string, std::size_t> exclusions_by_reaction;
};

User2AuditSummary audit_user2_snapshot(const Network& network, const Snapshot& snapshot, std::ostream& report);

} // namespace ccr

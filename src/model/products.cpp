#include "products.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace ccr {
namespace {

constexpr double tolerance = 1e-12;

void check_term(const Term& term) {
    if (term.species.empty() || !std::isfinite(term.coefficient) || term.coefficient <= 0) {
        throw std::invalid_argument("Invalid product/reactant term.");
    }
}

} // namespace

SelectivityImport import_selectivity_roundoff(const std::vector<double>& raw) {
    if (raw.empty()) throw std::invalid_argument("Selectivity vector is empty.");
    SelectivityImport imported;
    long double raw_sum = 0, physical_sum = 0;
    for (const double value : raw) {
        if (!std::isfinite(value) || value < -tolerance || value > 1 + tolerance) {
            throw std::invalid_argument("Selectivity correction exceeds the roundoff import policy.");
        }
        raw_sum += value;
        imported.negative_roundoff_values += value < 0 ? 1 : 0;
        const double physical = value < 0 ? 0 : value;
        imported.fractions.push_back(physical);
        physical_sum += physical;
    }
    imported.raw_sum = static_cast<double>(raw_sum);
    if (std::abs(raw_sum - 1) > tolerance || physical_sum <= 0) throw std::invalid_argument("Selectivity sum is outside the roundoff import policy.");
    for (std::size_t i = 0; i < raw.size(); ++i) {
        imported.fractions[i] = static_cast<double>(imported.fractions[i] / physical_sum);
        const double change = std::abs(imported.fractions[i] - raw[i]);
        if (change > tolerance) throw std::invalid_argument("Selectivity correction exceeds the roundoff import policy.");
        imported.max_absolute_change = std::max(imported.max_absolute_change, change);
    }
    return imported;
}

std::map<std::string, double> product_coefficients(const Reaction& reaction, const std::vector<double>& fractions) {
    if (reaction.reversible || reaction.kind == ReactionKind::extended_species_set || reaction.reactants.empty() ||
        reaction.product_groups.empty() || reaction.product_groups.size() != fractions.size() ||
        (reaction.kind == ReactionKind::simple && reaction.product_groups.size() != 1)) {
        throw std::invalid_argument("Unsupported irreversible product-group definition.");
    }
    long double sum = 0;
    for (const double fraction : fractions) {
        if (!std::isfinite(fraction) || fraction < 0 || fraction > 1) throw std::invalid_argument("Product-group weights must be finite and in [0,1].");
        sum += fraction;
    }
    if (std::abs(sum - 1) > tolerance) throw std::invalid_argument("Product-group weights must sum to one.");
    for (const auto& term : reaction.reactants) check_term(term);
    std::map<std::string, double> result;
    for (std::size_t i = 0; i < fractions.size(); ++i) {
        if (reaction.product_groups[i].empty()) throw std::invalid_argument("Product group is empty.");
        for (const auto& term : reaction.product_groups[i]) {
            check_term(term);
            auto& coefficient = result[term.species];
            coefficient += fractions[i] * term.coefficient;
            if (!std::isfinite(coefficient)) throw std::overflow_error("Product coefficient overflow.");
        }
    }
    return result;
}

std::map<std::string, double> component_source_terms(const Reaction& reaction, const std::vector<double>& fractions,
                                                      double rate_kmol_m3_bed_s) {
    if (!std::isfinite(rate_kmol_m3_bed_s) || rate_kmol_m3_bed_s < 0) throw std::invalid_argument("Irreversible rate must be finite and nonnegative.");
    auto result = product_coefficients(reaction, fractions);
    // Reactants are consumed once per reaction event, not once per alternative.
    for (const auto& term : reaction.reactants) result[term.species] -= term.coefficient;
    for (auto& [species, value] : result) {
        (void)species;
        value *= rate_kmol_m3_bed_s;
        if (!std::isfinite(value)) throw std::overflow_error("Component source term overflow.");
    }
    return result;
}

} // namespace ccr

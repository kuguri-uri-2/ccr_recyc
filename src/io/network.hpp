#pragma once

#include <cstddef>
#include <filesystem>
#include <string>
#include <string_view>
#include <vector>

namespace ccr {

enum class ReactionKind { simple, product_groups, extended_species_set };

struct Term {
    std::string species;
    double coefficient = 1.0;
};

struct Reaction {
    std::size_t index = 0;
    std::size_t source_line = 0;
    std::string name;
    std::string source_equation;
    int user_class = 0;
    bool reversible = false;
    ReactionKind kind = ReactionKind::simple;
    std::vector<Term> reactants;
    std::vector<std::vector<Term>> product_groups;
    std::vector<std::string> extended_reactants;
    std::vector<std::string> extended_products;
};

struct Network {
    std::vector<std::string> species;
    std::vector<Reaction> reactions;
    std::string driving_force_unit;
    std::string rate_constant_time_scale;
};

struct ElementBalance {
    std::size_t reaction_index = 0;
    // Ordinary product groups are one-based; zero means unresolved EXT1.
    std::size_t product_group = 0;
    // Residuals use products minus reactants, in atoms per reaction event.
    double carbon_residual = 0.0;
    double hydrogen_residual = 0.0;
    bool evaluable = false;
    std::string note;
};

Network load_mechanism(const std::filesystem::path& path);
Network parse_mechanism(std::string_view text);
std::vector<ElementBalance> audit_elements(const Network& network);
std::string reaction_kind_name(ReactionKind kind);

}  // namespace ccr

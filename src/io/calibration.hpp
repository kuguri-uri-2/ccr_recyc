#pragma once
#include <filesystem>
#include <string>
#include <vector>

namespace ccr::detail {
struct Factor {
    std::string name;
    double value;
    bool applied = false;
};

struct FactorSet {
    double beds = 0;
    std::vector<Factor> factors;
};

FactorSet read_factors(const std::filesystem::path&);
}

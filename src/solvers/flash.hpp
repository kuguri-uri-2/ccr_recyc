#pragma once
#include "simulation/separator.hpp"

namespace ccr::detail {

struct SrkFlashParameters;
SeparatorPhases solve_srk_flash(const SrkFlashParameters&, const std::vector<double>& flows, double efficiency);
}

#pragma once

namespace ccr::detail {

// Solve Z^3 - Z^2 + coefficient*Z - attraction_product = 0 for an admissible phase root.
double solve_compressibility_cubic(double coefficient, double attraction_product, double lower_bound, bool vapor);
}

#include "compressibility.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace ccr::detail {
double solve_compressibility_cubic(double coefficient, double attraction_product, double b, bool vapor) {
    const double p = coefficient - 1.0 / 3;
    const double q = coefficient / 3 - attraction_product - 2.0 / 27;
    const double discriminant = q * q / 4 + p * p * p / 27;
    if (discriminant >= 0) {
        const double root = std::sqrt(discriminant);
        const double z = 1.0 / 3 + std::cbrt(-q / 2 + root) + std::cbrt(-q / 2 - root);
        if (z > b) return z;
    } else {
        const double radius = 2 * std::sqrt(-p / 3);
        const double angle = std::acos(std::clamp(-4 * q / (radius * radius * radius), -1.0, 1.0)) / 3;
        constexpr double third_turn = 2.0943951023931954923;
        const double largest = 1.0 / 3 + radius * std::cos(angle);
        if (vapor && largest > b) return largest;
        const double smallest = 1.0 / 3 + radius * std::cos(angle + third_turn);
        if (smallest > b) return smallest;
        const double middle = 1.0 / 3 + radius * std::cos(angle - third_turn);
        if (middle > b) return middle;
        if (largest > b) return largest;
    }
    throw std::runtime_error("No admissible SRK root at separator conditions.");
}

}

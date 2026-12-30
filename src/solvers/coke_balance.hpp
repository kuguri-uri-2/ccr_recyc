#pragma once
#include <algorithm>
#include <cmath>
#include <cstddef>

namespace ccr::detail {

template<class Evaluate>
bool solve_coke_balance(double guess, double absolute_tolerance, double relative_tolerance,
                        std::size_t max_iterations, const Evaluate& evaluate) {
    for(std::size_t iteration=0;iteration<max_iterations;++iteration) {
        const auto predicted=evaluate(guess);
        if(!predicted) return false;
        const double tolerance=absolute_tolerance+relative_tolerance*std::max(guess,*predicted);
        if(std::abs(guess-*predicted)<=tolerance) return true;
        guess=*predicted;
    }
    return false;
}
}

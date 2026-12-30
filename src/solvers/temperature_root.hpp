#pragma once
#include <cmath>
#include <stdexcept>

namespace ccr::detail {

template<class Residual, class Derivative>
double solve_temperature_root(double low, double high, double temperature, double tolerance,
    const Residual& residual_at, const Derivative& derivative_at) {
    for(int j=0;j<70;++j) {
        const double residual=residual_at(temperature);
        if(std::abs(residual)<=tolerance) return temperature;
        if(residual<0) low=temperature;else high=temperature;
        const double next=temperature-residual/derivative_at(temperature);
        temperature=next>low&&next<high?next:(low+high)/2;
    }
    throw std::runtime_error("Adiabatic energy root did not converge.");
}
}

#pragma once
/// simd_mc/analytic/black_scholes.hpp
/// Black-Scholes-Merton closed forms for European vanilla options.
///
/// One shared implementation for the demo, the tests and the benchmarks, which
/// previously each carried their own copy of the formula. Double precision
/// throughout: these are reference values the Monte Carlo engine is checked
/// against, so they should not share its float32 rounding.

#include "../core/finite.hpp"
#include <cmath>
#include <cstdint>
#include <stdexcept>

namespace simd_mc::analytic {

namespace detail {

using simd_mc::detail::finite;

inline void validate_vanilla(double spot, double strike, double rate,
                             double dividend, double volatility,
                             double maturity) {
    for (double x : {spot, strike, rate, dividend, volatility, maturity})
        if (!finite(x))
            throw std::invalid_argument("analytic: nonfinite contract input");
    if (!(spot > 0 && strike > 0))
        throw std::invalid_argument("analytic: spot and strike must be positive");
    if (!(volatility > 0) || !(maturity > 0))
        throw std::invalid_argument(
            "analytic: volatility and maturity must be positive");
}

inline double norm_cdf_bs(double x) {
    return 0.5 * std::erfc(-x / std::sqrt(2.0));
}

} // namespace detail

/// European call under Black-Scholes-Merton (continuous dividend yield).
inline double black_scholes_call(double spot, double strike, double rate,
                                 double dividend, double volatility,
                                 double maturity) {
    detail::validate_vanilla(spot, strike, rate, dividend, volatility, maturity);
    const double sd = volatility * std::sqrt(maturity);
    const double d1 = (std::log(spot / strike) +
                       (rate - dividend + 0.5 * volatility * volatility) * maturity) / sd;
    const double d2 = d1 - sd;
    return spot * std::exp(-dividend * maturity) * detail::norm_cdf_bs(d1) -
           strike * std::exp(-rate * maturity) * detail::norm_cdf_bs(d2);
}

/// European put under Black-Scholes-Merton (continuous dividend yield).
inline double black_scholes_put(double spot, double strike, double rate,
                                double dividend, double volatility,
                                double maturity) {
    detail::validate_vanilla(spot, strike, rate, dividend, volatility, maturity);
    const double sd = volatility * std::sqrt(maturity);
    const double d1 = (std::log(spot / strike) +
                       (rate - dividend + 0.5 * volatility * volatility) * maturity) / sd;
    const double d2 = d1 - sd;
    return strike * std::exp(-rate * maturity) * detail::norm_cdf_bs(-d2) -
           spot * std::exp(-dividend * maturity) * detail::norm_cdf_bs(-d1);
}

} // namespace simd_mc::analytic

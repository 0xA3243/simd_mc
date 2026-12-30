#pragma once

#include "../core/finite.hpp"
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

namespace simd_mc::structured {

struct Market {
    std::vector<double> spots;
    std::vector<double> volatilities;
    std::vector<double> dividend_yields;
    std::vector<std::vector<double>> correlation;
    double rate = 0.0;
};

enum class EngineUsed { Simd = 1, Deterministic };

struct QuoteResult {
    double mean = 0.0;
    double std_error = 0.0;
    double difference = 0.0;
    double difference_std_error = 0.0;
    EngineUsed engine = EngineUsed::Simd;
};

namespace detail {
struct Cholesky {
    double l00, l10, l11;
};

inline Cholesky factor(const Market& m) {
    using simd_mc::detail::finite;
    if (m.spots.size() != 2 || m.volatilities.size() != 2 || m.dividend_yields.size() != 2 ||
        m.correlation.size() != 2 || !finite(m.rate))
        throw std::invalid_argument("expected two assets and a finite rate");
    for (std::size_t i = 0; i < 2; ++i) {
        if (!finite(m.spots[i]) || m.spots[i] <= 0 ||
            !finite(m.volatilities[i]) || m.volatilities[i] < 0 ||
            !finite(m.dividend_yields[i]) || m.correlation[i].size() != 2)
            throw std::invalid_argument("invalid asset parameters");
    }
    constexpr double tol = 1e-10;
    for (std::size_t i = 0; i < 2; ++i) {
        for (std::size_t j = 0; j < 2; ++j) {
            const double x = m.correlation[i][j];
            if (!finite(x) || x < -1.0 - tol || x > 1.0 + tol ||
                std::abs(x - m.correlation[j][i]) > tol ||
                (i == j && std::abs(x - 1.0) > tol))
                throw std::invalid_argument("invalid correlation matrix");
        }
    }
    const double l00 = std::sqrt(m.correlation[0][0]);
    const double l10 = m.correlation[1][0] / l00;
    const double residual = m.correlation[1][1] - l10 * l10;
    if (residual < -tol)
        throw std::invalid_argument("correlation matrix is not positive semidefinite");
    return {l00, l10, std::sqrt(std::max(0.0, residual))};
}
} // namespace detail
} // namespace simd_mc::structured

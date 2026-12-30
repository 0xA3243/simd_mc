#pragma once
/// simd_mc/payoffs/european.hpp
/// european call/put payoff. max() compiles to vmaxps

#include "../core/simd_compat.hpp"
#include "../core/finite.hpp"
#include <stdexcept>

namespace simd_mc::payoffs {

enum class OptionType { Call, Put };

template <OptionType Type>
struct European {
    float strike = 100.0f;

    /// Reject a non-finite or negative strike: a NaN strike makes every
    /// intrinsic comparison false, so the option silently prices 0 with
    /// all paths "simulated". Called once by price() before any
    /// simulation, keeping evaluate() branch-free. The finiteness check
    /// inspects the exponent bits: std::isfinite can be optimised away
    /// under the library's -ffast-math flags. Strike 0 stays legal.
    void validate() const {
        if (!detail::finite(strike) || strike < 0.0f)
            throw std::invalid_argument(
                "European strike must be finite and non-negative");
    }

    template <typename V>
    [[nodiscard]] V evaluate(V terminal_spot, V survival_weight) const {
        V zero = V(0.0f);
        V intrinsic;
        if constexpr (Type == OptionType::Call) {
            intrinsic = simd_max(terminal_spot - V(strike), zero);
        } else {
            intrinsic = simd_max(V(strike) - terminal_spot, zero);
        }
        return intrinsic * survival_weight;
    }
};

using Call = European<OptionType::Call>;
using Put  = European<OptionType::Put>;

} // namespace simd_mc::payoffs

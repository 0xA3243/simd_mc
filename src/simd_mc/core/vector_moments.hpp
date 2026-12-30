#pragma once

#include <experimental/simd>

namespace simd_mc::detail {

// Stable independent Welford updates across a vector of paths.
// Keep the count reciprocal outside the per-quote loop under fast-math.
template<class V>
[[gnu::always_inline]]
inline void update_vector_moments(V value, double count,
                                  typename V::mask_type valid,
                                  V& mean, V& m2) {
    const V delta = value - mean;
    const V next = mean + delta / V(count);
    std::experimental::where(valid, m2) = m2 + delta * (value - next);
    std::experimental::where(valid, mean) = next;
}

} // namespace simd_mc::detail

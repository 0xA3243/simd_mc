#pragma once

#include <bit>
#include <cstdint>

namespace simd_mc::detail {

// Test the exponent directly. Fast-math can optimise std::isfinite away.
constexpr bool finite(float x) noexcept {
    return (std::bit_cast<std::uint32_t>(x) & 0x7f800000u) != 0x7f800000u;
}

constexpr bool finite(double x) noexcept {
    return (std::bit_cast<std::uint64_t>(x) & 0x7ff0000000000000ull) != 0x7ff0000000000000ull;
}

} // namespace simd_mc::detail

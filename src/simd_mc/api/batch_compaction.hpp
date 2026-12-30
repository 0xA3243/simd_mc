#pragma once

#include "../compaction/strategies.hpp"

namespace simd_mc::batch_detail {
// Apply one survivor permutation to every piece of numeric path state.
inline void compact_state(MaskV live, FloatV& spot, FloatV& low,
                          FloatV& high, IntV& steps) {
#if defined(__AVX512F__)
    const auto mask = __builtin_bit_cast(__mmask16, live);
    spot = __builtin_bit_cast(FloatV, _mm512_maskz_compress_ps(mask, __builtin_bit_cast(__m512, spot)));
    low = __builtin_bit_cast(FloatV, _mm512_maskz_compress_ps(mask, __builtin_bit_cast(__m512, low)));
    high = __builtin_bit_cast(FloatV, _mm512_maskz_compress_ps(mask, __builtin_bit_cast(__m512, high)));
    steps = __builtin_bit_cast(IntV, _mm512_maskz_compress_epi32(mask, __builtin_bit_cast(__m512i, steps)));
#elif defined(__AVX2__)
    const unsigned bits = _mm256_movemask_ps(__builtin_bit_cast(__m256, live));
    const auto indices = compaction::detail::permutation(bits);
    spot = __builtin_bit_cast(FloatV, _mm256_permutevar8x32_ps(__builtin_bit_cast(__m256, spot), indices));
    low = __builtin_bit_cast(FloatV, _mm256_permutevar8x32_ps(__builtin_bit_cast(__m256, low), indices));
    high = __builtin_bit_cast(FloatV, _mm256_permutevar8x32_ps(__builtin_bit_cast(__m256, high), indices));
    steps = __builtin_bit_cast(IntV, _mm256_permutevar8x32_epi32(__builtin_bit_cast(__m256i, steps), indices));
#else
    const unsigned bits = _mm_movemask_ps(__builtin_bit_cast(__m128, live));
    spot = __builtin_bit_cast(FloatV, compaction::detail::compact_shuffle_sse2(__builtin_bit_cast(__m128, spot), bits));
    low = __builtin_bit_cast(FloatV, compaction::detail::compact_shuffle_sse2(__builtin_bit_cast(__m128, low), bits));
    high = __builtin_bit_cast(FloatV, compaction::detail::compact_shuffle_sse2(__builtin_bit_cast(__m128, high), bits));
    steps = __builtin_bit_cast(IntV, compaction::detail::compact_shuffle_sse2(__builtin_bit_cast(__m128, steps), bits));
#endif
}
}

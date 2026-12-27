#pragma once

#include <cuda_runtime.h>
#include <cstdint>

namespace simd_mc::cuda {

// The same first two Sobol dimensions and shift mixer as rng::Sobol.
// Group by logical path, so a refill cannot change a survivor's future draws.
struct Sobol32 {
    unsigned radial, phase;
    std::uint64_t seed, base;

    static constexpr std::uint64_t stride = 0x9e3779b97f4a7c15ULL;

    __device__ static Sobol32 start(std::uint64_t seed, unsigned id) {
        const unsigned i = id & 31;
        const unsigned g = i ^ (i >> 1);
        // The first five direction words of dimension two, bit reversed.
        const unsigned y = (g & 1) ^ ((g & 2) ? 3 : 0) ^ ((g & 4) ? 5 : 0)
                         ^ ((g & 8) ? 15 : 0) ^ ((g & 16) ? 17 : 0);
        const auto group = static_cast<std::uint64_t>(id >> 5);
        return {__brev(g), __brev(y), seed, ((group << 32) + 1) * stride};
    }

    __device__ uint2 words(unsigned step) const {
        auto x = (base + step * stride) ^ seed;
        x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
        x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
        x ^= x >> 31;
        return {radial ^ static_cast<unsigned>(x), phase ^ static_cast<unsigned>(x >> 32)};
    }

    __device__ float2 normal_pair(unsigned step) const {
        const uint2 w = words(step);
        // Centre the 23-bit cells and fold the phase into [-pi/2, pi/2].
        const float u = (w.x >> 9) * 0x1p-23f + 0x1p-24f;
        const int cells = static_cast<int>((w.y >> 8) & 0x007ffffe);
        const float theta = (0x003fffff - cells) * (6.2831853071795864f * 0x1p-24f);
        // The hardware log has absolute error near one. Use the first two
        // terms of -2 log(1-d) there to avoid magnifying it in the square root.
        const float d = 1.0f - u;
        const float radius = sqrtf(d < 0x1p-9f ? d * (2.0f + d) : -2.0f * __logf(u));
        float sine, cosine;
        __sincosf(theta, &sine, &cosine);
        const float r = __uint_as_float(__float_as_uint(radius) ^ (w.y & 0x80000000u));
        // Round before the model update, even when that update can fuse.
        return {__fmul_rn(r, sine), __fmul_rn(r, cosine)};
    }
};

// Keep this in path state. Starting another path discards any unused draw.
struct NormalStream {
    Sobol32 points;
    unsigned index;
    float spare;

    __device__ static NormalStream start(std::uint64_t seed, unsigned id) {
        return {Sobol32::start(seed, id), 0, 0};
    }

    __device__ float next() {
        const unsigned i = index++;
        if (i & 1) return spare;
        const float2 z = points.normal_pair(i >> 1);
        spare = z.y;
        return z.x;
    }
};

} // namespace simd_mc::cuda

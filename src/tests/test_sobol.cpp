#include <simd_mc/rng/sobol.hpp>
#ifdef NDEBUG
#undef NDEBUG
#endif
#include <array>
#include <bit>
#include <cassert>
#include <cmath>

int main() {
    using simd_mc::FloatV;
    using simd_mc::rng::Sobol;

    // Pin the lane transpose itself: lane i of dimension d must hold point i
    // of dimension d from the upstream generator, lane-by-lane. The moment
    // and strata checks below cannot see a lane/point or dim/row mix-up.
    {
        ::sobol::Generator<::sobol::Scramble::None> gen(2);
        std::array<float, 2 * ::sobol::W> rows{};
        gen.generate_packed(::sobol::W, rows.data());
        for (unsigned d = 0; d < 2; ++d) {
            const auto pts = simd_mc::rng::detail::points(d);
            for (unsigned i = 0; i < ::sobol::W; ++i) {
                const std::uint32_t word = simd_mc::rng::detail::lane_words[d][i];
                const float expected =
                    std::bit_cast<float>((word >> 9) | 0x3F800000u) - 1.0f;
                assert(rows[2 * i + d] == expected);
                assert(pts[i] == word);
            }
        }
    }

    // Uniforms stay strictly inside (0, 1) and have the right moments. The
    // mantissa conversion keeps 23 bits, so the bounds are tightened to what a
    // float can resolve.
    {
        Sobol<FloatV> rng(12345u);
        double sum = 0.0, sum_sq = 0.0, min = 1.0, max = 0.0;
        long n = 0;
        for (int i = 0; i < 40000; ++i) {
            const FloatV u = rng.next_uniform();
            unsigned strata = 0;
            for (std::size_t k = 0; k < FloatV::size(); ++k) {
                const float v = u[k];
                assert(v > 0.0f && v < 1.0f);
                strata |= 1u << static_cast<unsigned>(v * FloatV::size());
                sum += v;
                sum_sq += static_cast<double>(v) * v;
                min = std::fmin(min, static_cast<double>(v));
                max = std::fmax(max, static_cast<double>(v));
                ++n;
            }
            assert(strata == (1u << FloatV::size()) - 1);
        }
        const double mean = sum / static_cast<double>(n);
        const double variance = sum_sq / static_cast<double>(n) - mean * mean;
        assert(std::abs(mean - 0.5) < 0.01);
        assert(std::abs(variance - 1.0 / 12.0) < 0.005);
        assert(max - min > 0.99);
    }

    // Normal draws retain standard normal moments across SIMD widths.
    {
        Sobol<FloatV> rng(999u);
        double sum = 0.0, sum_sq = 0.0;
        long n = 0;
        for (int i = 0; i < 40000; ++i) {
            const FloatV z = rng.next_normal();
            for (std::size_t k = 0; k < FloatV::size(); ++k) {
                const double v = z[k];
                assert(std::isfinite(v) && std::abs(v) < 8.0);
                sum += v;
                sum_sq += v * v;
                ++n;
            }
        }
        const double mean = sum / static_cast<double>(n);
        const double variance = sum_sq / static_cast<double>(n) - mean * mean;
        assert(std::abs(mean) < 0.02);
        assert(std::abs(variance - 1.0) < 0.05);
    }

    // Double-precision Box–Muller references for the first four lanes at
    // seed 42, with phases near both ends of each half turn.
    {
        Sobol<FloatV> single(42), paired(42);
        const auto normal = single.next_normal();
        const auto [first, second] = paired.next_normal_pair();
        constexpr std::array cosine{-0.0969777500, 0.0458862677, 0.3596978298, -1.2845810425};
        constexpr std::array sine{-1.8280859893, 0.8649823606, -0.0190815347, 0.0681454701};
        for (std::size_t lane = 0; lane < cosine.size(); ++lane) {
            assert(std::abs(normal[lane] - cosine[lane]) < 4e-6);
            assert(std::abs(first[lane] - cosine[lane]) < 4e-6);
            assert(std::abs(second[lane] - sine[lane]) < 4e-6);
        }
    }

    // Reproduce the stream for the same seed and retain the upper seed bits.
    {
        Sobol<FloatV> a(7u), b(7u), c(0x100000007ULL);
        bool same = true, differs = false;
        for (int i = 0; i < 64; ++i) {
            const FloatV x = a.next_uniform();
            const FloatV y = b.next_uniform();
            const FloatV z = c.next_uniform();
            for (std::size_t k = 0; k < FloatV::size(); ++k) {
                same = same && (x[k] == y[k]);
                differs = differs || (x[k] != z[k]);
            }
        }
        assert(same);
        assert(differs);
    }

    // Successive normals and the two coordinates of a same-step pair must
    // decorrelate for each path, even when draws are interleaved with uniforms.
    {
        Sobol<FloatV> rng(123456789u);
        FloatV pair_cross(0.0f), lag_cross(0.0f), bridge_cross(0.0f);
        auto previous = rng.next_normal();
        constexpr int count = 40000;
        for (int i = 0; i < count; ++i) {
            const auto current = rng.next_normal();
            const auto bridge = rng.next_uniform();
            const auto [first, second] = rng.next_normal_pair();
            lag_cross += previous * current;
            pair_cross += first * second;
            bridge_cross += current * (bridge - FloatV(0.5f));
            previous = current;
        }
        for (std::size_t lane = 0; lane < FloatV::size(); ++lane) {
            assert(std::abs(lag_cross[lane] / count) < 0.025);
            assert(std::abs(pair_cross[lane] / count) < 0.025);
            assert(std::abs(bridge_cross[lane] / count) < 0.01);
        }
    }
}

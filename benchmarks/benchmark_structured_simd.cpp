// Compare one worker with the requested worker count on the same SIMD paths.
// Usage: benchmark_structured_simd [paths] [repeats] [workers]

#include <simd_mc/simd_mc.hpp>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <string>
#include <vector>

#if defined(__x86_64__) || defined(_M_X64)
#include <x86intrin.h>
#define HAVE_TSC 1
#endif

using namespace simd_mc::structured;
using Clock = std::chrono::steady_clock;

namespace {

// --- provenance ------------------------------------------------------------

std::string cpu_model() {
    std::ifstream in("/proc/cpuinfo");
    std::string line;
    while (std::getline(in, line))
        if (line.rfind("model name", 0) == 0) {
            const auto colon = line.find(':');
            if (colon != std::string::npos) {
                std::string s = line.substr(colon + 1);
                while (!s.empty() && s.front() == ' ') s.erase(s.begin());
                return s;
            }
        }
    return "unknown";
}

const char* isa_name() {
#if defined(__AVX512F__)
    return "avx512";
#elif defined(__AVX2__)
    return "avx2";
#else
    return "sse2";
#endif
}

void header(std::size_t paths, std::size_t repeats) {
    std::printf("# simd_mc structured benchmark\n");
    std::printf("# cpu: %s\n", cpu_model().c_str());
    std::printf("# isa: %s  simd_width: %d floats\n", isa_name(),
                static_cast<int>(simd_mc::simd_width));
    std::printf("# compiler: %s\n",
#if defined(__GNUC__) && !defined(__clang__)
                ("gcc " __VERSION__)
#elif defined(__clang__)
                ("clang " __VERSION__)
#else
                "unknown"
#endif
    );
    std::printf("# OpenMP: %d\n", _OPENMP);
    std::printf("# paths: %zu  repeats: %zu  metric: median of timed repetitions\n", paths, repeats);
}

// --- timing ----------------------------------------------------------------

struct Timing {
    double median_ms = 0.0;
    double min_ms = 0.0;
    double cycles_per_path = 0.0;
};

template <class Fn>
Timing measure(std::size_t paths, std::size_t repeats, Fn&& fn) {
    std::vector<double> ms;
    std::vector<std::uint64_t> cycles;
    ms.reserve(repeats);
    cycles.reserve(repeats);
    for (std::size_t i = 0; i <= repeats; ++i) {   // run 0 is warm-up
        const auto t0 = Clock::now();
        const std::uint64_t c0 =
#ifdef HAVE_TSC
            __rdtsc();
#else
            0;
#endif
        fn();
        const std::uint64_t c1 =
#ifdef HAVE_TSC
            __rdtsc();
#else
            0;
#endif
        const auto t1 = Clock::now();
        if (i == 0) continue;
        ms.push_back(std::chrono::duration<double, std::milli>(t1 - t0).count());
        cycles.push_back(c1 - c0);
    }
    std::sort(ms.begin(), ms.end());
    std::sort(cycles.begin(), cycles.end());
    Timing t;
    t.median_ms = ms[ms.size() / 2];
    t.min_ms = ms.front();
    t.cycles_per_path = static_cast<double>(cycles[cycles.size() / 2]) /
                        static_cast<double>(paths);
    return t;
}

// --- workloads -------------------------------------------------------------

std::vector<PhoenixTerms> phoenix_terms() {
    std::vector<PhoenixTerms> out;
    for (int i = 0; i < 8; ++i)
        out.push_back({.reference_spots = {100, 100},
                       .observation_times = {0.25, 0.5, 0.75, 1},
                       .payment_times = {0.25, 0.5, 0.75, 1},
                       .coupon_barriers = {0.7, 0.7, 0.7, 0.7},
                       .coupon_rates = {0.02, 0.02, 0.02, 0.02},
                       .autocall_barriers = {1.0 + 0.01 * i, 1.0 + 0.01 * i,
                                             1.0 + 0.01 * i, 1.0 + 0.01 * i},
                       .notional = 100, .downside_barrier = 0.6, .memory = true});
    return out;
}

std::vector<RainbowTerms> rainbow_terms() {
    std::vector<RainbowTerms> out;
    for (int i = 0; i < 8; ++i)
        out.push_back({.reference_spots = {100, 100}, .maturity = 1, .payment_time = 1,
                       .strike = 1.0 + 0.01 * i, .notional = 100, .best_of = true, .is_call = true});
    return out;
}

bool agree(const std::vector<QuoteResult>& a, const std::vector<QuoteResult>& b) {
    if (a.size() != b.size() || a.size() != 8) return false;
    for (std::size_t i = 0; i < a.size(); ++i) {
        if (a[i].engine != EngineUsed::Simd || b[i].engine != EngineUsed::Simd ||
            a[i].mean != b[i].mean || a[i].std_error != b[i].std_error ||
            a[i].difference != b[i].difference ||
            a[i].difference_std_error != b[i].difference_std_error) return false;
    }
    return true;
}

} // namespace

int main(int argc, char** argv) {
    std::size_t paths = argc > 1 ? std::strtoull(argv[1], nullptr, 10) : 100000;
    std::size_t repeats = argc > 2 ? std::strtoull(argv[2], nullptr, 10) : 25;
    if (paths < 2 || repeats < 1) {
        std::fprintf(stderr, "usage: %s [paths>=2] [repeats>=1]\n", argv[0]);
        return 1;
    }
    const int workers = argc > 3 ? std::atoi(argv[3]) : 0;

    Market m{{100, 100}, {0.2, 0.2}, {0, 0}, {{1, 0.5}, {0.5, 1}}, 0.05};
    if (workers < 0) return 1;
    const auto pt = phoenix_terms();
    const auto rt = rainbow_terms();

    header(paths, repeats);
    std::puts("case,engine,workers,median_ms,min_ms,ns_per_path,cycles_per_path");
    auto compare = [&](const char* name, auto price) {
        auto run = [&](int count) {
            const auto timing = measure(paths, repeats, [&] { (void)price(count); });
            const double ns = timing.median_ms * 1e6 / static_cast<double>(paths);
            std::printf("%s,simd,%d,%.3f,%.3f,%.3f,%.1f\n", name, count,
                        timing.median_ms, timing.min_ms, ns, timing.cycles_per_path);
        };
        run(1);
        if (workers != 1) run(workers);
        return agree(price(1), price(workers));
    };
    const bool rainbow = compare("rainbow8", [&](int w) { return simd::price_rainbow(m, rt, paths, 42, w); });
    const bool phoenix = compare("phoenix8", [&](int w) { return simd::price_phoenix(m, pt, paths, 42, w); });
    std::printf("# seeded worker agreement: %s\n", rainbow && phoenix ? "exact" : "FAILED");
    return rainbow && phoenix ? 0 : 2;
}

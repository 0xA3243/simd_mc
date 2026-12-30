# simd_mc

**Monte Carlo pricing for barrier options and structured products in C++23.**

A knock-out barrier option dies the moment its path touches the barrier. In a
SIMD Monte Carlo that path keeps occupying its lane while doing no work — the
*dead lane* problem. `simd_mc` compacts the survivors to the left of the
register each step and refills the vacated lanes with fresh paths, so lane
utilisation stays above 90% instead of decaying to 25–45%.

Structured Monte Carlo uses SIMD for two-asset Phoenix notes and Rainbow
options. Quotes in a sheet must share observation and payment times. The
scalar engine has been removed. Unsupported inputs fail without a retry.
See [upgrading existing code](reference/api.md#upgrading-existing-code) and
[the limits for each product](reference/products.md#structured-pricing-limits).

The header-only build requires [Sobol](https://github.com/bsandham/sobol)
v0.5.0 or later, OpenMP and an x86-64 SIMD target. See the
[build requirements](tutorials/getting-started.md#requirements) and
[installation instructions](tutorials/getting-started.md#install).

```cpp
#include <simd_mc/simd_mc.hpp>

auto result = simd_mc::price(
    simd_mc::models::GBM{.risk_free_rate = 0.05f, .volatility = 0.20f},
    simd_mc::barriers::DownAndOutBridge{.level = 80.0f, .vol = 0.20f},
    simd_mc::payoffs::Call{.strike = 100.0f},
    simd_mc::SimConfig{.initial_spot = 100.0f, .n_paths = 1'000'000, .n_steps = 252,
                       .T = 1.0f, .risk_free_rate = 0.05f});

// result.price, result.std_error, result.paths_simulated, result.lane_utilisation
```

## Where to go next

| If you want to… | Read |
|:--|:--|
| build it and price something today | [Getting started](tutorials/getting-started.md) |
| understand why compaction is worth it | [The dead lane problem](explanation/dead-lanes.md) |
| reproduce the numbers in this repo | [Run the benchmarks](how-to/run-the-benchmarks.md) |
| add Heston, a new payoff, a new refill rule | [Add a model, barrier or payoff](how-to/add-a-model-or-payoff.md) |
| price structured products or calculate spot delta | [Structured product pricing](structured_products.md) |
| check supported contracts and their limits | [Supported products](reference/products.md) |
| price an American vanilla option | [API overview](reference/api.md#latticeprice_american) |
| value a seasoned Phoenix | [Phoenix lifecycle valuation](phoenix-lifecycle.md) |
| assess deployment gaps | [Production roadmap](production-roadmap.md) |
| compare structured-product measurements | [Structured benchmarks](explanation/structured-benchmarks.md), [FinancePy comparison](explanation/financepy-benchmark.md) |
| measure SIMD worker scaling | [Benchmark structured pricing](explanation/benchmarking.md) |
| use the vectorised structured path | [Vectorised structured pricing](explanation/vectorised-structured.md) |
| contribute a missing capability | [Phoenix payment dates](https://github.com/bsandham/simd_mc/issues/9) or [three-asset Rainbow pricing](https://github.com/bsandham/simd_mc/issues/10) |
| look up a type or function | [API overview](reference/api.md) |
| check the SIMD claims yourself | [Assembly verification](explanation/assembly-verification.md) |
| skip CMake entirely | [Build without CMake](how-to/build-with-bazel.md) |

## The short version of the evidence

- **Assembly-verified kernels.** Vectorised `exp`, `log`, `sincos`, Sobol draws, the
  step counter and the compaction path are checked against generated assembly,
  with the commands in [Assembly verification](explanation/assembly-verification.md).
- **Numerics validated against closed form.** Vanilla prices against
  Black-Scholes, barrier prices against the continuous-monitoring analytical
  formula, knock-in via knock-in/knock-out parity, and Brownian-bridge correction cutting
  the discrete-monitoring error by 9.1x.
- **Barrier shared-path batching.** Eight compatible quotes priced in one SIMD batch
  take 76.4 ms instead of 694.5 ms as eight separate prices (9.1x).
- **Tests in CI.** CTest targets on GCC, including a compile-only check
  of the AVX-512 path.

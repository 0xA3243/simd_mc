# Getting started

Price a down-and-out barrier option with a Brownian-bridge correction in five
minutes.

## Requirements

| Component | Minimum | Why |
|:--|:--|:--|
| Compiler | GCC 11+ | ships `std::experimental::simd` in libstdc++ |
| Language mode | `-std=c++23` | `std::experimental::simd`, `std::bit_cast`, designated initialisers |
| CMake | 3.25+ | for CMake builds and CTest |
| Sobol | 0.5.0 | SIMD random draws and indexed path nets |
| OpenMP | required | CMake links the C++ runtime, including for single-worker runs |

Use GCC and libstdc++ on x86-64. Compile for SSE2, AVX2 or AVX-512F.
An eight-lane AVX build requires AVX2 for packed integer operations and compaction.
Unsupported combinations fail at compile time. If upgrading, remove
`-DSIMD_MC_ENABLE_OPENMP=OFF` from your configuration and check the
[API changes](../reference/api.md#upgrading-existing-code).

## Build

Install [Sobol](https://github.com/bsandham/sobol#install-and-consume) and set `CMAKE_PREFIX_PATH` to its installation prefix if needed.

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
```

Set `SimConfig::n_threads = 1` or pass `workers = 1` to a structured pricer
to measure single-worker performance. Direct builds need `-fopenmp` at compile and link time.

## Test

```bash
ctest --test-dir build --output-on-failure
```

The suite includes convergence checks against closed-form prices, engine
invariants, structured-product checks, and an AVX-512 compile check.

## Run the demo

```bash
./build/main
```

`src/main.cpp` walks through the pricing cases (vanilla, discrete barrier,
bridge-corrected barrier, knock-in parity, batch, conditional last step) and
prints each result next to its analytical value.

## Price something yourself

```cpp
#include <simd_mc/simd_mc.hpp>

auto result = simd_mc::price(
    simd_mc::models::GBM{.risk_free_rate = 0.05f, .volatility = 0.20f},
    simd_mc::barriers::DownAndOutBridge{.level = 80.0f, .vol = 0.20f},
    simd_mc::payoffs::Call{.strike = 100.0f},
    simd_mc::SimConfig{
        .initial_spot   = 100.0f,
        .n_paths        = 1'000'000,
        .n_steps        = 252,       // daily monitoring for one year
        .T              = 1.0f,
        .risk_free_rate = 0.05f
    });
```

To compile directly, use the headers from your Sobol installation prefix:

```bash
g++ -std=c++23 -O3 -march=native -fopenmp -I src -I"$CMAKE_PREFIX_PATH/include" your_file.cpp -o your_file -lm
```

What comes back:

| Field | Meaning |
|:--|:--|
| `price` | discounted option value |
| `std_error` | Monte Carlo standard error, from Welford's online variance |
| `paths_simulated` | exactly the requested path count |
| `lane_utilisation` | average share of live SIMD lanes, 0–1 |
| `truncated` | `true` if the path count could not be met exactly |

## Check that it is actually vectorised

```bash
g++ -std=c++23 -O3 -march=native -ffast-math -fopenmp -S -Isrc -I"$CMAKE_PREFIX_PATH/include" examples/structured_simd.cpp -o /tmp/structured_simd.s
grep -c "call.*expf" /tmp/structured_simd.s    # 0
grep -c "call.*logf" /tmp/structured_simd.s    # 0
```

CI runs these checks on the structured demo. Other programs may call scalar
math functions during setup. See [Assembly verification](../explanation/assembly-verification.md)
for how to inspect the pricing loop.

## Next

- [Run the benchmarks](../how-to/run-the-benchmarks.md) to reproduce the published numbers.
- [Build without CMake](../how-to/build-with-bazel.md) if the project you are adding this
  to already uses Bazel.

## Install

Use a fresh installation prefix when upgrading. Installing over a previous
version can leave old headers such as `structured/engine_scalar.hpp` on disk.

```bash
cmake -S . -B build -DCMAKE_INSTALL_PREFIX=/path/to/prefix
cmake --install build
```

In the consuming project, set `CMAKE_PREFIX_PATH` to that prefix and link:

```cmake
find_package(simd_mc CONFIG REQUIRED)
target_link_libraries(your_target PRIVATE simd_mc::simd_mc)
```

The target requires C++23 and propagates the OpenMP compile and link flags.
Set the target architecture on the consuming application.

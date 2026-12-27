# CUDA path engine

The CUDA core runs independent paths with a shared maximum horizon. It has
no product types, pricing entry points or dependency on the CPU SIMD headers.
It lives in `src/simd_mc/cuda/`. The normal CPU build leaves CUDA disabled.

## Warp scheduling

A CPU SIMD register [packs survivors and refills empty lanes](dead-lanes.md).
On a GPU, moving every field of a survivor would cost a shuffle per field.
The warp instead compacts the **indices of the vacancies**. Each of its 32
threads owns one path's state, ID and age.

1. A warp owns a disjoint interval of logical path IDs called a tile. It starts
   up to 32 paths and advances each until it stops, matures or reaches the
   next refill check. Every transition still runs its stop check.
2. A ballot identifies empty lanes. If at least the threshold are empty,
   each counts the set bits below its own bit. Those ranks give consecutive
   IDs from the warp's cursor. All threads advance the cursor by the same
   count, capped by the number of unstarted paths.
3. Each selected lane starts from scratch at age zero. Survivors stay in
   their original threads. Once the cursor reaches the end of the tile,
   the warp drains without further scheduling votes.

For example, if lanes 2, 5, 12 and 31 finish, their ranks are 0, 1, 2 and 3.
With only two paths left to admit, lanes 2 and 5 take them. A threshold of
at most 32 guarantees progress even when the whole warp empties.

| Schedule | Behaviour |
| --- | --- |
| `Fixed` | One path per thread, with independent early exit. Useful for uniform lifetimes. |
| `Refill<1, 1>` | Check after every step and fill every hole. |
| `Refill<>` | Check every eight steps, refill at four vacancies, 512 paths per warp. |
| `Refill<4, 8, 128>` | Same checks, four times as many warps for a given path count. |

Tile size is a compile-time choice. Large tiles amortise the final drain.
Small tiles expose more parallelism and reduce imbalance between warps.
There is no global queue or work stealing. A tile containing unusually
long paths can hold up the launch.

## Kernel contract

`engine.cuh` provides an asynchronous `launch<Schedule>` on a caller's
CUDA stream. The launch accepts positive path and step counts and two
compile-time device policies. Both must work with divergent lanes.

- `process.start(id)` returns fresh, default-constructible, assignable state.
- `process.step(state, age)` advances one transition at zero-based age and
  returns true to stop. A stop on the final step takes precedence over maturity.
- `emit(id, state, steps, stopped)` runs exactly once for each admitted path.
  Write results by ID. Completion order varies between schedules.

An optional device buffer with `warp_count<Schedule>(paths)` 64-bit elements
records issued lane-steps per warp. Each scheduling interval contributes
32 times the largest number of transitions taken by any lane in that interval.
Summing individual path lengths gives live lane-steps. Their ratio measures
utilisation of the simulated steps, not hardware occupancy. Omitting the
buffer compiles out the measurement code.

## Random draws and statistics

`sobol.cuh` uses the first 32 points of the first two Sobol dimensions.
Each logical group of 32 paths and each pair index get a digital shift using
the CPU engine's SplitMix64 mixer. The seed, logical ID and pair index
determine the draw regardless of scheduling. Grouping differs from the CPU
engine, so equal CPU and GPU seeds give different paths.

`NormalStream` retains the second Box–Muller normal in the path state.
Initialise it in `start` so a newly admitted path cannot inherit a spare.
The transform uses centred 23-bit uniforms and folded phase. Near one it
computes the squared radius with the first two terms of the log expansion.
The tests compare raw words with the installed Sobol table and both
normal outputs with a double-precision reference.

`moments.cuh` optionally reduces a device array of terminal samples to
count, mean and centred sum of squares with FP64 Chan merges in CUB.
The reduction tree can vary by GPU. Samples within a shifted group are
dependent. Use independent randomisations for uncertainty estimates.
The pathwise variance alone does not give a standard error for this sampler.

## Reproduce the benchmark

Use the usual [Sobol installation](../tutorials/getting-started.md) and an
SM 80 or newer GPU. Set `CMAKE_CUDA_ARCHITECTURES` explicitly for a
cross-build. The default is the local GPU.

```bash
cmake -S . -B build/cuda -DCMAKE_BUILD_TYPE=Release \
    -DSIMD_MC_ENABLE_CUDA=ON -DCMAKE_CUDA_COMPILER=/usr/local/cuda/bin/nvcc
cmake --build build/cuda --target test_cuda_engine benchmark_cuda_engine -j2
ctest --test-dir build/cuda -R cuda_engine --output-on-failure
./build/cuda/benchmark_cuda_engine
```

The benchmark starts a float random walk at zero and stops when it falls
below the given floor or reaches 252 transitions. Seed 42 is shared by all
schedules. The direct comparator is a dedicated CUDA kernel with one path
per thread, a compile-time horizon, two steps per normal pair and early exit
after either step. The benchmark compares terminal bits and step counts
against this kernel for every path, with and without instrumentation.

Measurements used a GeForce RTX 4070 SUPER under WSL2, CUDA 12.8.93,
`sm_89`, NVCC `-O3 -std=c++17`, GCC 14.2 host compiler, i5-14600KF,
one host thread and 128 threads per block. Each invocation rotates the
kernel order, warms each kernel three times and records eleven CUDA event
timings. Cells show the median of three invocation medians in milliseconds
and the range of those medians. They include draws, transitions and output
writes. They exclude transfers, setup, work counters and moment reduction.

| Paths | Floor | Mean steps | Direct ms | Refill ms | Tile | Live lanes direct → refill | Direct / refill |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 100,000 | −0.5 | 27.47 | 0.063 [0.063–0.070] | 0.039 [0.038–0.043] | 128 | 13.32% → 37.77% | 1.64× |
| 100,000 | −4 | 96.75 | 0.063 [0.063–0.071] | 0.073 [0.073–0.081] | 128 | 38.40% → 69.37% | 0.87× |
| 100,000 | −1000 | 252 | 0.063 [0.063–0.071] | 0.117 [0.117–0.130] | 128 | 100% → 100% | 0.54× |
| 4,194,304 | −0.5 | 27.48 | 1.923 [1.922–2.139] | 0.635 [0.634–0.701] | 512 | 13.33% → 64.98% | 3.03× |
| 4,194,304 | −4 | 96.90 | 2.298 [2.296–2.303] | 1.641 [1.640–1.642] | 512 | 38.48% → 85.81% | 1.40× |
| 4,194,304 | −1000 | 252 | 2.306 [2.302–2.312] | 3.497 [3.480–3.498] | 512 | 100% → 100% | 0.66× |

The speedup column uses the median of the three within-run ratios.
For frequent early exits at 100,000 paths the default 512-path tile
took 0.085 ms, slower than the direct kernel. The smaller tile kept
more warps busy. For uniform paths use fixed lanes. These results measure
scheduling on a synthetic walk. Product workloads and time to a given
pricing error need separate benchmarks.

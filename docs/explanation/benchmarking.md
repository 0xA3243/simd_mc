# Benchmark structured pricing

`benchmark_structured_simd` measures the same eight rainbow options and eight
Phoenix notes with one worker and with the requested worker count. The market
has two assets with spot and reference 100, 20% volatility, 0.5 correlation
and a 5% rate. Both sheets use seed 42.

```
g++ -std=c++23 -O3 -march=native -ffast-math -fopenmp -Isrc -I"$CMAKE_PREFIX_PATH/include" \
    benchmarks/benchmark_structured_simd.cpp -o /tmp/bsimd
/tmp/bsimd                # 100k paths, 25 repeats
/tmp/bsimd 400000 30 4    # 400k paths, 30 repeats, 4 workers
```

Each row reports median and minimum elapsed time, nanoseconds per path and
reference cycles per path. The worker column is the requested count, where
zero uses the OpenMP default. The harness discards one warm-up call.
Divide the one-worker median by the multi-worker median to measure scaling
on this machine. Record the exact compile flags with the output.

After timing, the benchmark compares all four quote statistics across worker
counts and exits with code 2 on disagreement. With a single worker it checks
repeatability. The numerical tests compare against analytical prices and
saved double-precision estimates.

## Hardware counters

```sh
perf stat -e cycles,instructions,branches,branch-misses, \
             fp_arith_inst_retired.256b_packed_single \
             ./build/benchmark_structured_simd 100000 5 1
```

`fp_arith_inst_retired.*_packed_single` is a direct count of vector FP
operations — it proves the vectorisation is real, independently of any timing.
It is not wired into CI because it needs privileged access on most runners;
run it locally when you want the strongest possible statement.

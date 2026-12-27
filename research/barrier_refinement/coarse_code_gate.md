# Coarse last-hit implementation gate

2026-10-16. Standalone scalar research files only: `coarse.hpp`,
`test_coarse.cpp`, and `coarse_probe.cpp`. The initial five-method implementation
and production code are unchanged. This implements the exact coarse last-hit
family derived in THEORY_REVIEW.md; it makes no novelty or monotone-efficiency
claim.

## Build and tests

```sh
g++ -std=c++20 -O3 -Wall -Wextra -Wpedantic -Werror -fno-fast-math -ffp-contract=off -I research/barrier_refinement research/barrier_refinement/test_coarse.cpp -o /tmp/barrier_test_coarse
g++ -std=c++20 -O3 -Wall -Wextra -Wpedantic -Werror -fno-fast-math -ffp-contract=off -I research/barrier_refinement research/barrier_refinement/coarse_probe.cpp -o /tmp/barrier_coarse_probe
/tmp/barrier_test_coarse
/tmp/barrier_coarse_probe --paths 1000 --replicates 2 --steps 17 --barrier 95 --strike 100 --volatility .2 --seed 20261019
```

g++ 13.3.0 strict builds passed without warnings. The test executable reports
**PASS 812697 coarse checks**. An additional `-O1 -g -fsanitize=undefined
-fno-sanitize-recover=all` build passed without a sanitizer report. The small
nondivisor probe produced a clean header and 14 CSV data rows; compiler metadata
and the analytical baseline timing are separate stderr lines.

Tests cover:

- Exact value-bit and Work identities with frozen reflected_weight at C=1, and
  frozen bridge_cv at C=M for M>1, over 2000 paths each for M=1,2,17,64 and
  H=80,95,99. Both endpoint methods are delegated directly, without a selector.
- An unavoidable endpoint overlap at M=1: C=1 and C=M name the same grid, but
  the frozen reflected and CV formulas have slightly different final rounding
  and crossing counters. The implementation prioritizes exact C=1 reflected
  identity there and checks CV agreement numerically. It has no statistical
  effect; full-grid exact identity applies for M>1.
- Strictly increasing integer-floor nodes for nondivisor M=17,63 and M=64 with
  C=2,4,8,16; invalid C=0 and C>M; initial touch, zero volatility and zero maturity.
- Last-hit masses against independent extended-precision calculations, selector
  normalization and selected intervals. Exponents range from 1e-18 (large interval
  variance) through 1000 (q below the double exponential range). Q and selector
  calculations retain the latter in logs; no arbitrary probability cutoff is used.
- Twenty-four preregistered paired expectation gates: H=80/95/99,
  sigma=.2/.2/.4, M=17/64, and C=2/4/8/16. Each uses 30000 paths and fixed seed
  `0x43b6c2a9 + scenario + 11*M`, compares against the strong full-grid CV at six
  paired standard errors plus 1e-8, and passes. All samples are finite and
  nonnegative. Repeated values and counters are tested directly.

The largest absolute standardized paired difference among these 24 gates was
approximately 2.55; this is a correctness smoke test, not confirmatory inference.
No full benchmark sweep was performed by this implementation task.

Reproducibility check, excluding only elapsed_seconds column 19, passed:

```sh
diff <(/tmp/barrier_coarse_probe --paths 1000 --replicates 3 --steps 17 --seed 42 | cut -d, -f1-18,20-) <(/tmp/barrier_coarse_probe --paths 1000 --replicates 3 --steps 17 --seed 42 | cut -d, -f1-18,20-)
```

## Algorithm and accounting

For 1<C<M, coarse nodes are `floor(k*M/C)` and use ordinary bridges conditional
on the common terminal draw, with bridge-purpose normals indexed by actual global
node number. A nonpositive coarse observation makes the correction zero.
On all-positive nodes, log weights are
`log(q_i) + sum_{j>i}log(s_j)`; log-sum-exp gives log(Q) and normalized last-hit
selection probabilities without forming a tiny Q. Tag 5, node 0 supplies the
independent selector uniform. The final product combines log(g), log(Q), and
the selected reflected positive-prefix log weight.

Only fine observations before or within the selected interval are sampled.
Earlier intervals use ordinary bridges and exit on a nonpositive fine observation.
The selected interval uses its own negative endpoint and the integrated reflected
weight. Later intervals require no fine simulation. The selected interval does
not receive a second q multiplier. Coarse and fine normals have disjoint node
identities, and no path or scheduling state is retained.

For intermediate C, bridge_steps counts each visited coarse observation (including
the terminal), then each generated fine interior observation. Already observed
coarse endpoints are not reevaluated inside fine loops. Normals and uniforms count
actual transforms/conversions; the selector adds one uniform. Crossing_evals counts
each evaluated coarse crossing/survival exponent and every selected-interval
positive-prefix survival factor. Endpoint delegations preserve their original
counter definitions exactly. Early exits are reflected in all counters.

## Probe contract and limits

The CLI flags match the original probe. It emits the mandatory `bridge_cv`
baseline, labeled `coarse_intervals=0` as a sentinel, plus `coarse_last_hit` rows
for C=1,2,4,8,16,64,M, excluding C>M and removing duplicates. Every random value
is a correction; `total_price` adds continuous_call exactly once. Full-grid C=M
rows intentionally duplicate the baseline samples as an observable endpoint
check, apart from the M=1 rounding overlap noted above.

Timing order rotates and reverses across replicates; analytic baseline cost is
excluded and separately reported. Timed cost includes allocations, validation,
sample statistics, counter accumulation and checksums, and excludes CSV formatting.
This scalar implementation allocates per path; no allocation cost is hidden.

The base core's finite-input dynamic-range and near-zero sign-decision limitations
continue to apply. Extreme interval exponents can themselves overflow or underflow;
these cases are outside the tested economic parameter range. The standalone
extended-precision tail oracle was validated on Linux long double. No coefficient
tuning, validation-seed selection, or performance conclusion is part of this gate.

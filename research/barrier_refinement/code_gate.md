# Executable reference gate

2026-10-16, Linux g++ 13.3.0. This is a standalone research implementation;
production source is untouched. Windows interop was unavailable in this session.

## Build and execution

```sh
g++ -std=c++20 -O3 -Wall -Wextra -Wpedantic -fno-fast-math -ffp-contract=off -I research/barrier_refinement research/barrier_refinement/test_core.cpp -o /tmp/barrier_test_core
g++ -std=c++20 -O3 -Wall -Wextra -Wpedantic -fno-fast-math -ffp-contract=off -I research/barrier_refinement research/barrier_refinement/probe.cpp -o /tmp/barrier_probe
/tmp/barrier_test_core
/tmp/barrier_probe --paths 2000 --replicates 3 --steps 16 --barrier 95 --strike 100 --volatility 0.2 --seed 20261016
cmake -S research/barrier_refinement -B /tmp/barrier_refinement_build -DCMAKE_BUILD_TYPE=Release
cmake --build /tmp/barrier_refinement_build -j2
ctest --test-dir /tmp/barrier_refinement_build --output-on-failure
```

Strict standalone build: no compiler warnings; **PASS 612137 checks**.
CMake build: **1/1 CTest passed**, approximately 0.28 seconds for that test run.
The small probe emits one header and 15 numeric CSV data rows, with metadata on
stderr. The analytical baseline for its contract is **5.6362581090698116**.
This smoke output is not a significance or performance conclusion.

## Tested contracts and independent oracles

- All three published Philox4x32-10 known-answer vectors (zero, all ones, and pi
  inputs) were checked against the primary [Random123 test vectors](https://github.com/DEShawResearch/random123/blob/main/tests/kat_vectors).
  The implementation matches the zero output `6627e8d5 e169c58d bc57ac4c 9b00dbd8`.
- Open uniforms include explicit minimum/maximum counter-word conversions;
  seed/path/node/purpose identities and repeatability are tested.
- Supplied sign-pattern fixtures and exact zeros are tested. One-date corrections
  equal `g*q` per path, with one terminal normal and no inner normals/coins.
- Seven fixed-endpoint two-date cases cover endpoint distances from 0.01 to 8.
  Independent deterministic Gaussian integration checks both the conditional mean
  `q-Phi(-(a+b)/sqrt(v))` and the analytical second moment in THEORY_REVIEW.md.
  The negative midpoint half is integrated analytically because the weight jumps
  at zero; the contractual exact-zero value has no probability mass.
- Twelve continuous-price cases independently integrate the ordinary terminal
  Gaussian density times conditional survival and payoff. Cases include H<K,
  H=K, H>K, negative rates and positive dividends; absolute tolerance is 3e-9
  plus 2e-10 relative. This does not reuse the killed-density analytical helper.
- Initial touch, zero volatility, zero maturity, deterministic terminal knockout,
  rejected invalid/nonfinite contracts, and finite nonnegative samples are tested.
- Statistical gates were fixed before execution: 40000 paths for each of three
  contracts H=80/95/99, steps=16/32/64, sigma=.2/.2/.4, seeds
  `0x92d68ca2 + scenario`. All four alternatives agree with forward within six
  paired standard errors plus 1e-8. Direct coin-minus-weight means also pass six
  standard errors, and coin-minus-weight second moments are positive beyond that
  conservative sampling allowance. No per-path coin/weight ordering is asserted.

Observed coin-minus-weight means (standard errors), followed by differences in
correction second moments (standard errors):

| H | Mean difference | Second-moment difference |
|---|---|---|
| 80 | 0.000137967 (0.000209159) | 0.00179111 (0.0000531038) |
| 95 | 0.0013887 (0.00901665) | 3.21306 (0.121538) |
| 99 | -0.00252426 (0.0245212) | 23.7768 (2.88099) |

Reproducibility check (exit 0; only elapsed_seconds column 18 is removed):

```sh
diff <(/tmp/barrier_probe --paths 1000 --replicates 3 --steps 16 --seed 7 | cut -d, -f1-17,19-) <(/tmp/barrier_probe --paths 1000 --replicates 3 --steps 16 --seed 7 | cut -d, -f1-17,19-)
```

An additional `-O1 -g -fsanitize=undefined -fno-sanitize-recover=all` strict build
also passed the complete suite without a sanitizer report.

## Output and accounting contract

`forward` and `bridge_plain` return discounted full payoffs. `bridge_cv`,
`reflected_coin`, and `reflected_weight` return corrections only. The probe labels
this as `value_kind` and adds the analytical continuous price exactly once for
`total_price`. Its variance/SE refer to the random component, which is also the
variance/SE of that total price. Welford accumulation and a value-bit checksum
make the samples observable. Each replicate uses `seed + replicate`.

Method timing order rotates and reverses deterministically across replicates.
Analytical baseline evaluation occurs once before all timed loops, and its
separate duration is reported on stderr. Timings include sample validation,
variance accumulation, counter addition and checksum accumulation; they exclude
CSV formatting. Compare equal targets using variance times seconds per path.

Normals count actual Box-Muller outputs (one per indexed normal), uniforms count
the two actual midpoint conversions per normal plus one per crossing coin.
`bridge_steps` counts visited bridge observations including the exact terminal
endpoint, which uses no normal. `crossing_evals` counts executed interval crossing
probability/survival evaluations plus terminal q when a reflected sample survives.
Forward performs no bridge or crossing work. No nominal full-path counters are
substituted after early exits.

Counter words encode path low/high, node index, purpose; key words encode seed
low/high. Purpose 1 is the common terminal normal, 2 is bridge normals, 3 is
chronological normals, and 4 is crossing coins. All non-forward methods share
terminal draws. No mutable RNG state depends on scheduling or prior paths.

## Numerical scope

Simulation is strict FP64 without fast-math/contraction. The closed-form analytical
reference uses long-double intermediate arithmetic and log-CDF/log-difference
evaluation to reduce cancellation; its API returns double. Its accuracy tests are
independent of that implementation. Bridge means use integer remaining-step
ratios; the terminal is assigned exactly. Positive-prefix products use logs and
branched `log(-expm1(-z))` / `log1p(-exp(-z))`, preserving crossing probabilities
that would disappear if interval survival rounded to one. There are no heuristic
small-weight exits.

These tests cover the declared scalar GBM experiments, not every representable
finite input. Extremely small/large volatility or maturity can underflow/overflow
variance; extreme rate/payoff scales can overflow, and probabilities below the
FP64 range can underflow. Underflow events have no separate public counter in the
specified Work API. Generic high-dynamic-range accuracy and sensitivity to
near-zero sign decisions remain unvalidated. No variance domination relative to
the strong full-grid CV baseline, novelty, stable Greeks, or multiasset claim is
made by this code gate.

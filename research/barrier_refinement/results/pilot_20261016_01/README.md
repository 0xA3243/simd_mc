# First pilot: reflected versus unshifted full-grid control

Exploratory result, 2026-10-16. Not a confirmatory result or field-level advancement claim.

The fixed matrix was H={80,95,99}, sigma={0.2,0.4}, monitoring counts={16,64,256}, with S=K=100, r=0.05, dividend=0 and T=1. Each method used 20,000 paths in each of three independent seed replicates. All 18 scenarios and all five methods are retained. Sources of uncertainty include sample variance estimation, timing noise, and comparison with further variance-reduction methods not yet measured.

The ratio below is `(variance * seconds/path)_bridge_cv / (variance * seconds/path)_reflected_weight`; above one favors reflection. It is a projected asymptotic equal-standard-error efficiency ratio, **not measured end-to-end speedup at a prescribed error tolerance**. The control is the unshifted, coefficient-one, full-grid conditional continuous-price residual. This is not the strongest possible published or tuned control.

| Barrier | Volatility | 16 dates | 64 dates | 256 dates |
|---|---:|---:|---:|---:|
| 80 | 0.2 | 75.83 | 103.08 | 121.15 |
| 80 | 0.4 | 7.94 | 10.02 | 13.94 |
| 95 | 0.2 | 2.49 | 3.19 | 4.26 |
| 95 | 0.4 | 1.15 | 1.52 | 2.08 |
| 99 | 0.2 | 0.89 | 0.81 | 1.08 |
| 99 | 0.4 | 0.85 | 0.75 | 0.80 |

Mean differences are consistent with Monte Carlo noise in this pilot; this is not proof of unbiased code or independent deterministic accuracy validation. Cross-method samples share indexed terminal/bridge random inputs. The summary therefore reports the conservative sum of marginal standard errors for a difference, not the independent-sample square-root-of-sums rule. No per-path covariance is retained in these CSVs. The independent analytical/quadrature and paired statistical tests live in `test_core.cpp`.

## Interpretation and next falsifiers

Reflection appears especially promising for rare continuous hits, where ordinary bridge samples rarely visit the paths contributing to the discrete-minus-continuous correction. Near the initial barrier it loses in several cases. This pattern argues for regime-dependent selection and further conditioning, not a universal replacement.

Required next comparisons: the published continuity-shifted control with correct early-stop conditional continuation; the exact coarse last-hit family; endpoint importance sampling; independently tuned control coefficients; conditional/QMC and deterministic low-dimensional solvers. These numbers alone do not establish novelty or practical advantage against those alternatives.

## Reproduce and audit

Run `test_core.cpp`, compile `probe.cpp` using g++13.3 with `-std=c++20 -O3 -Wall -Wextra -Wpedantic -fno-fast-math -ffp-contract=off`, then:

```sh
python3 research/barrier_refinement/run_pilot.py --probe /tmp/barrier_probe --output /tmp/barrier_pilot_new
```

The runner pins its child process to the first allowed logical CPU (CPU0 in this run). The WSL virtual machine reports Intel Core i5-14600KF and 16 logical CPUs. No GPU execution occurred. Method order rotates/reverses across replicates. Timed loops include validation, RNG, arithmetic, statistics and checksums; they exclude CSV formatting and the one-time analytic baseline. Baseline timing is retained in metadata. CPU frequency, neighboring workload and virtualization are not controlled; precision-efficiency inference needs replication.

`raw.csv` contains all 270 rows; `summary.csv` contains 90 pooled rows; `metadata.json` records all commands, compiler reports, seeds and affinity. Persisting CSVs normalized CRLF to LF; universal-newline text was checked identical to the original output.

Estimator source SHA256 at run time:

- core.hpp: `40c09f1049a4f1997726574642840f8f3206f11bdfc55aad970c6450cc1d8a21`
- probe.cpp: `1af107846737fd26deabeca0605fd732c1709e7f214325c704406855930db1a7`
- run_pilot.py: `3804851a7c1adb50ed68a63140cb881202d0083cc513161654c99f46432393ef`

Later test additions do not alter these estimator/probe sources. Raw persisted CSV SHA256 is `10a629f817f838bea6079a832dbba0982063ce1355a05e5e53773a99877824c8`.

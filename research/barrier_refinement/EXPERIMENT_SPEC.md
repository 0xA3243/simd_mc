# First executable experiment

## Scope

Strict-double scalar GBM down-and-out European call with no rebates, constant H, and exactly `steps` equally spaced monitoring dates including T. Initial touch also knocks out. This is a testbed, not a claim of a general production API. No production headers are modified.

## Files and interface

Namespace `barrier_research` in `core.hpp` (C++20, standard library only).

```cpp
struct Contract {
  double spot=100, strike=100, barrier=95, rate=.05, dividend=0, volatility=.2, maturity=1;
  unsigned steps=256;
};
struct Work { std::uint64_t normals=0, uniforms=0, bridge_steps=0, crossing_evals=0; };
enum class Method { forward, bridge_plain, bridge_cv, reflected_coin, reflected_weight };
struct Sample { double value=0; Work work{}; };
std::array<std::uint32_t,4> philox4x32(std::array<std::uint32_t,4> counter,
                                    std::array<std::uint32_t,2> key);
double continuous_call(const Contract&);
Sample sample(const Contract&, Method, std::uint64_t seed, std::uint64_t path);
double reflected_weight(std::span<const double> values, double variance_per_interval);
```

For forward/bridge_plain, sample.value is a discounted discrete payoff. For bridge_cv/reflected methods, sample.value is ONLY the continuous-price correction; callers add continuous_call once to the mean. This distinction must be in CLI output. Work counters count actual operations, not nominal paths*steps.

Provide validation that rejects nonfinite/invalid positive-domain inputs, volatility<0, maturity<0, steps==0; sensible deterministic results for sigma==0 or T==0. Random state must not depend on prior paths or scheduling.

## Randomness and bridge

Use standard Philox4x32-10, NOT the production custom two-word hash. Counter words encode path low, path high, node/draw index, purpose; key words encode 64-bit seed. Document purpose tags for terminal normal, bridge normals, chronological forward normals and crossing coins. Construct double uniforms strictly inside (0,1); a 52-bit midpoint conversion is valid. One Box-Muller normal from two uniforms per indexed node is sufficient for this experiment; count work honestly. Known zero-counter/key output: `6627e8d5 e169c58d bc57ac4c 9b00dbd8`; verify against primary Random123 test vectors.

Let a=log(spot/barrier), mu=rate-dividend-.5*sigma², v=sigma²*T. Sample terminal b=a+mu*T+sqrt(v)*Z_terminal; g=exp(-rate*T)*max(barrier*exp(b)-strike,0). All methods except forward share this terminal. If b<=0 or g==0, their returned payoff/correction is exactly zero and inner bridge work can be skipped.

Bridge recursion for current B at t and fixed endpoint e at T, next time t+dt: mean=B+(e-B)*dt/(T-t), variance=sigma²*dt*(T-t-dt)/(T-t). The terminal node is exactly e and uses no normal. Prefer exact integer step ratios to accumulating time. Ordinary bridge endpoint is b, reflected endpoint -b.

## Methods

- `forward`: log-GBM chronological exact transitions; early return on barrier hit; payoff at T. No unnecessary bridge calculations.
- `bridge_plain`: sample terminal then ordinary bridge; early return on nonpositive grid observation; return g if survives.
- `bridge_cv`: same ordinary bridge; if survives all observations return `g * (1-product interval continuous survival)`; use log1p/expm1 or otherwise stable complement, avoid early small-weight truncation. Include every interval, including last to b.
- `reflected_coin`: reflected bridge. While no continuous hit yet, positive-positive adjacent nodes have hit probability exp(-2*prev*curr/(sigma²*dt)); draw independent-purpose coin. Nonpositive endpoint guarantees prior hit. Transform observed value by current hit status and early return zero on transformed nonpositive. Return g*q if all transformed grid observations survive, q=exp(-2ab/v).
- `reflected_weight`: reflected bridge. Any exact zero observation returns zero. Before first negative observation, multiply positive-positive interval survival using -expm1(-2*prev*curr/(sigma²*dt)). The sign-changing interval gets no factor. After the first negative observation, any nonnegative node returns zero. Return g*q*prefix_weight. Do not generate continuous-hit coins. This integrates only coins, not sign-pattern indicators.

## Analytical continuous reference

Killed transition density for X_T on y>0 is N(y;a+mu*T,v) - exp(-2mu*a/sigma²)*N(y;-a+mu*T,v). Integrate max(H exp(y)-K,0) above L=max(0,log(K/H)) and discount. For normal mean m,

`J(m)=H*exp(m+v/2)*Phi((m+v-L)/sqrt(v)) - K*Phi((m-L)/sqrt(v))`.

Continuous call is discount*(J(a+mu*T)-exp(-2mu*a/sigma²)*J(-a+mu*T)). Handle degenerate cases before division. Validate against independent numerical quadrature of ordinary terminal density times conditional continuous survival, including H>K. Do not copy the known historically wrong barrier test helper.

## Tests before benchmarks

`test_core.cpp` must test actual implementation boundaries, not merely mirror it:

1. Published Philox zero known-answer; uniforms strictly interior and deterministic counter/path separation.
2. Supplied reflected skeleton fixtures: {1,-.5,-1} has weight1; {1,.5,-1} has weight1-exp(-1/vdt); {1,-.5,.2,-1} weight0; an internal zero weight0.
3. One-monitor reflected correction equals g*q path by path, with zero inner normals.
4. Two-monitor fixed-endpoint expectation via deterministic Gaussian quadrature of reflected_weight matches q-Phi(-(a+b)/(sigma*sqrt(T))) across small/large endpoint distances; use tolerances appropriate to tail cancellation and an independent stable formula where necessary.
5. Independent killed-density quadrature agrees with continuous_call for H<K, H=K, H>K and dividend/rate variants.
6. Initially touched, zero vol, T=0, invalid inputs, and finite statistics; chronological and bridge estimators agree within a predeclared conservative statistical test across fixed seeds.
7. Reflected coin and weighted versions agree in expectation; weighted second moment no larger within sampling uncertainty. Never assert per-sample ordering against the coin estimator.

## Executable probe

`probe.cpp` accepts `--paths N --replicates R --steps M --barrier H --strike K --volatility V --seed S`; default small enough to complete in under a minute. Emits CSV rows with contract, method, replicate, seed, n, mean correction/payoff, total price, sample variance, standard error, elapsed_seconds, and operation counters. Repeated seeds must be reproducible for values/work (timings vary). Use Welford stable variance and observable checksums. Each algorithm is timed separately, with analytic-baseline cost explicitly excluded or amortized and reported. Add compiler metadata in separate stderr lines or a clean sidecar, not into numeric CSV cells.

Initial fixed sweep: H={80,95,99}, sigma={.2,.4}, steps={16,64,256}, K=100, S0=100, r=.05, T=1. Start 20000 paths and 3 independent replicates as smoke, then choose larger preregistered validation budgets after seeing run cost (not selecting favorable scenarios). Include near-expiry, strike below barrier, and rare-survival stresses in the next phase. Metrics: empirical agreement and variance*seconds_per_path; speedups must compare same target and include strong bridge_cv baseline. No significance conclusion based solely on this first sweep.

## Build

Environment currently supports g++13.3 and /tmp output; repo-mount shell writes may be read-only. CMake target files are convenience only; standalone compile `g++ -std=c++20 -O3 -Wall -Wextra -Wpedantic -fno-fast-math -ffp-contract=off -I research/barrier_refinement ... -o /tmp/...`. User preference for Windows was attempted and interop blocked. Persistent text artifacts must use apply_patch. No dependency installation or escalation under current policy.

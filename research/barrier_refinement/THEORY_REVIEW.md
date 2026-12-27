# Independent mathematical review

Reviewed against `DESIGN.md` on 2026-10-16. These are derivations, not a literature novelty assessment or empirical performance result.

## Verdict and scope

The reflected construction and its prefix weight are correct in real arithmetic for a scalar constant-volatility Brownian bridge, a deterministic finite monitoring grid containing maturity, strictly positive initial and terminal distances, and a nonnegative terminal-only discounted payoff. They estimate the **finite-grid discrete price minus the continuously monitored price** exactly. No continuous-time discretization is introduced by sampling the finite bridge skeleton.

The initial state is assumed alive with `a>0`. If time zero is monitored, `a<=0` is already knocked out. A contract that starts below the barrier but first monitors later is a different case and is not covered by simply returning zero. Every monitored equality knocks out. In particular, any exact-zero reflected node must return zero, even if its following nodes are negative.

The claimed second-moment improvement applies to a signed coarse residual. It does not establish improvement over the full-grid continuous control residual, and it does not establish novelty, stable Greeks, or usefulness in correlated/path-dependent settings.

## Reflection and the exact conditional weight

Write `v=σ²T`, `q=exp(-2ab/v)`, `s=1-q`, for `a,b>0`. Constant drift disappears upon conditioning on the endpoint. For zero-drift Brownian motion, reflection after the first zero maps the paths ending at `-b` bijectively to paths ending at `b` that hit zero. The density ratio is

`p_T(a,-b)/p_T(a,b) = exp(-2ab/v) = q`.

Consequently an ordinary bridge `B:a→-b`, reflected after its first continuous zero, has exactly the ordinary `a→b` bridge law conditional on a continuous hit. Reflecting an *unconditioned drifted process* would require extra care; the argument here uses the drift-free conditional bridge law.

Let `B_0=a`, `B_n=-b`, with strictly increasing monitoring times. Suppose no sampled node is exactly zero, and let `k` be the first negative sampled node. It exists. The reflected finite skeleton survives if and only if:

1. There was no continuous zero in any interval ending at a positive node before `k`.
2. Every sampled node from `k` onward is negative.

The sign-changing interval needs no additional condition: it must contain a continuous zero, and its two monitored endpoints are positive after reflection. Multiple hidden crossings in that interval or later do not matter; reflection occurs once, after the first hit, and remains in force. An earlier hidden hit would turn the next positive sampled `B` node negative after reflection, so it necessarily fails finite-grid survival.

Conditional segment bridges are independent given the full skeleton. Thus, with `z_j=2B_{j-1}B_j/(σ²Δt_j)` on its positive prefix,

`W(B) = 1(all nodes from k onward are negative) × ∏_{j<k}(1-exp(-z_j))`.

Set `W=0` for any exact-zero node. Then `W=P(A_reflected | B skeleton)`, and

`E[g q W | a,b] = g P(A∩C | a,b) = g(r-s)`,

where `r=P(A|a,b)`. The factor `g` must be endpoint-measurable for this simple formula. A general path payoff cannot simply be multiplied by this survival weight without also treating its dependence on the reflection time and hidden path.

## Moments and equality cases

Before integrating hidden crossings, let `Z=gq I(A_reflected)`. Its conditional moments are

`E[Z]=g(r-s)`,

`E[Z²]=g²q(r-s)`.

For the signed residual `Y=g(I(A)-s)` under an ordinary bridge,

`E[Y²]=g²[r(1-2s)+s²]`,

`E[Y²]-E[Z²]=g²s(1-r) >= 0`.

Their conditional means agree; therefore this is also their conditional variance difference. Rao–Blackwellization gives

`E[(gqW)²] <= E[Z²]`,

with reduction `g²q² E[W(1-W)]`. The signed-residual comparison is an equality when `g=0`, `s=0`, or `r=1`; the Rao–Blackwell comparison is an equality precisely when `W` is almost surely binary (apart from the trivial zero multiplier). For finite positive endpoints and positive volatility/time, `0<q,s<1`. Maturity-only monitoring has `r=1,W=1` and zero conditional variance for both residuals. One or more strict interior monitoring times give `r<1` and a strictly positive signed-residual gap when `g>0`. With an interior date, a positive-probability reflected skeleton has `0<W<1`, making the hidden-coin integration strictly improve its own unintegrated version.

These comparisons also hold after averaging over an identical terminal distribution. A full-grid residual

`F=g I(A) [1-∏_j(1-q_j)]`

is a different Rao–Blackwellized estimator; no ordering between `F` and the reflected estimator follows from the inequality above. Costs, terminal sampling, endpoint payoffs, and conditional versus unconditional variance must be matched in comparisons.

## Exact one- and two-date oracles

One monitoring date means maturity alone: conditional correction `gq`, reflected weight identically one.

For two monitoring dates `u=θT` and `T`, with `0<θ<1`, define

`d²=σ²Tθ(1-θ)`,

`m=(1-θ)a-θb`,

`h=((1-θ)a+θb)/d > 0`,

`λ=2ab/(σ²T)`, `q=exp(-λ)`, `c=2a/(σ²u)`.

The ordinary midpoint value has mean `(1-θ)a+θb` and standard deviation `d`, so `r=Φ(h)`. The reflected value `Y` is `Normal(m,d²)` and

`W(Y)=1` for `Y<0`; `W(Y)=1-exp(-cY)` for `Y>0`; `W(0)=0`.

The value at zero is a contractual equality convention and does not change the expectation. Completing the square gives

`J_1=E[exp(-cY) I(Y>0)]=exp(λ) Φ(-h)`,

`E[qW]=q-Φ(-h)=r-1+q`.

Do **not** implement the last expression as `r-1+q`: it loses the tail when `r` rounds to one. With `erfcx(x)=exp(x²)erfc(x)` and

`h²/2-λ=m²/(2d²)`,

a stable oracle is

`E[qW]=q [1 - 0.5 exp(-m²/(2d²)) erfcx(h/√2)]`.

The bracket is between `1/2` and `1`, so this expression has no severe subtraction cancellation. Its exponentially small scale remains `q`; preserve that scale in logs if needed. At the midpoint, `h=(a+b)/(σ√T)` and `m/d=(a-b)/(σ√T)`, reproducing the design formula. For `a=b` at the midpoint the bracket simplifies to `1-0.5 erfcx(√2 a/(σ√T))`.

An exact second-moment oracle is also available. For `l=1,2`, set

`t_l=(((2l-1)(1-θ)a)+θb)/d > 0`,

`J_l=0.5 exp(-m²/(2d²)) erfcx(t_l/√2)`.

Then

`E[W]=1-J_1`,

`E[W²]=1-2J_1+J_2`,

`E[(gqW)²]=g²q²(1-2J_1+J_2)`.

This checks the implementation's mean and second moment independently of Monte Carlo. Variance formed by subtracting nearly equal moments can still lose precision; use extended precision or an independent quadrature when validating very small variances. There is no need to form the potentially overflowing factor `exp(λ)` in `J_1`.

## Robust finite-precision specification

- Validate strictly increasing representable times and positive finite interval lengths. Branch explicitly on initially knocked-out state, `b<=0`, zero payoff, `T=0`, and `σ=0` before formulas with denominators. Constant-drift zero-volatility paths are deterministic and monotone in log distance; handle the contract directly.
- For a sequential bridge with current value `x` at `t`, endpoint `e=-b`, and next time `u<T`, draw `Normal(x+(e-x)(u-t)/(T-t), σ²(u-t)(T-u)/(T-t))`. Assign the final node **exactly** `e`; do not draw a normal or apply a recursion at `t=T`. Use a numerically controlled mean evaluation and avoid overflow in equivalent algebraic forms. Ordinary bridge segments use the same rule with positive endpoint.
- Track a positive-prefix state and a negative-suffix state. A positive-to-negative transition adds no factor. A subsequent nonnegative node returns zero, and a zero node in either state returns zero. Before the first negative node, multiply only the positive-positive interval survival factors. A bridge sampled in tree order must still evaluate this criterion chronologically.
- Compute each survival factor as `-expm1(-z)`, not `1-exp(-z)`. Accumulate a logarithm if products may underflow. Evaluate `log(1-exp(-z))` with the usual stable two branches: `log(-expm1(-z))` for small `z`, `log1p(-exp(-z))` for larger `z`. Track underflow and floating-point zeros separately from mathematically impossible paths.
- Compute `log q=-2ab/(σ²T)` with overflow-aware scaling when the input range warrants it. If `q` or prefix weights can underflow while their product with a large payoff is representable, combine the final product in logs. A rounded-to-one survival or rounded-to-zero probability is a numerical limitation, not an exact probabilistic identity.
- No arbitrary small-weight early exit is unbiased. Zero payoff and logically impossible sign patterns allow exact exits. Record any approximation or numerical truncation explicitly. Sign decisions within floating-point error of zero are a separate numerical issue, requiring high-precision checks if those cases matter.
- Exact formulas presume ideal independent normals; finite precision uniforms/transforms and random-stream reuse are additional implementation errors to test. Mathematical unbiasedness alone does not establish an FP64 program's unbiasedness.

## Coarse last-hit extension: exact and implementable

Take a coarse grid that is a **subset of the actual monitoring grid**, including endpoints, and first sample its ordinary bridge skeleton. A nonpositive coarse monitored endpoint means zero correction. Conditional on all-positive coarse nodes, let interval `i` have continuous survival `s_i=1-q_i` and finite-grid survival `r_i`. The segment bridges are independent, hence

`D=P(A∩C_any | coarse skeleton)=∏_i r_i-∏_i s_i`

` = Σ_i (r_i-s_i)(∏_{j<i}r_j)(∏_{j>i}s_j)`.

This is the decomposition according to the **last coarse interval with a continuous hit**, not the last actual hitting time. Let `S=∏s_i`, `Q=1-S`, and

`p_i=q_i(∏_{j>i}s_j)/Q`.

These are valid probabilities: their numerators sum to `Q`. Sample `K` with these probabilities. Sample ordinary finite bridges in intervals before `K`, with survival indicator `A_before`; sample the reflected crossing-conditioned bridge only in `K`, with integrated weight `W_K`. Every later interval is continuously safe under this conditioning and therefore automatically survives its finer monitoring dates. Return

`g Q A_before W_K`.

Its conditional expectation is `gD`; its second moment is at most `g²QD`. Later intervals need no fine-path simulation for terminal-only payoffs. Earlier intervals may stop on the first failed monitored node. The hidden crossing history in those earlier intervals is unconstrained and must not receive an extra continuous-survival factor.

Useful endpoints of this construction:

- Endpoints-only coarse grid: the proposed reflected estimator.
- Coarse grid equal to the full monitoring grid: `A_before=W_K=1`, yielding exactly the established full-grid residual `gQ`. No random interval selection is necessary in this case.

This supplies an exact family interpolating between the two estimators. It does **not** prove monotone variance or cost improvement as the coarse grid is refined, because the probability spaces and conditioning change. A measured search over coarse grids must keep tuning separate from validation.

For stable interval selection, form log weights `log q_i + Σ_{j>i}log s_j`, normalize by log-sum-exp, and retain the corresponding log `Q`; alternatively compute `Q=-expm1(Σ log s_i)` where representable. A naive `1-product(s_i)` loses rare-hit mass. If added coarse points are not actual monitoring dates, a nonpositive added point does **not** imply discrete knockout, so this simple extension no longer applies.

## Assessment

The core estimator survives mathematical falsification, and the two-date oracle plus exact coarse last-hit family provide concrete next validation targets. Claims of field-level advancement require comparison with the strong full-grid residual and relevant conditional/survival Monte Carlo literature. The sign-pattern discontinuities, scalar constant-volatility restriction, and terminal-only payoff assumption remain material limits.

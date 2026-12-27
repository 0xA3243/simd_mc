# Sign-conditioned reflected bridges and terminal importance sampling

Independent derivation, 2026-10-16. This note establishes identities and limitations, not novelty or measured efficiency. The setup is the scalar constant-volatility, terminal-payoff model in `DESIGN.md` and `THEORY_REVIEW.md`.

## 1. Fixed sign-pattern importance sampler

Let `B_0=a>0`, `B_n=-b<0`, with `n-1` interior monitoring dates. Let `f_i(y|x)` be the exact ordinary bridge transition density at date `i`, conditional on current value `x` and the terminal value `-b`. For each `k∈{1,...,n}`, define

`E_k={B_i>0 for i<k, B_i<0 for k<=i<n}`.

The terminal negative node is deterministic. The events `E_k` are disjoint, and their union is the single-sign-change event. On `E_k`, define

`W_k=∏_{i<k}(1-exp(-2B_{i-1}B_i/(σ²Δt_i)))`.

Choose `K=k` with any probabilities `p_k>0` summing to one. At each interior date draw `B_i` from `f_i` truncated to the sign prescribed by `k`. If its untruncated conditional mean and standard deviation are `m_i,d_i`, the truncation probability is

`α_i^+(x)=Φ(m_i/d_i)` for a positive node,

`α_i^-(x)=Φ(-m_i/d_i)` for a negative node.

Let `L_k=∏_{i=1}^{n-1}α_i^{sign(k,i)}(B_{i-1})`. The proposal density is

`h_k(B)=1(E_k) f(B)/L_k(B)`.

Therefore

`R=gq L_K W_K/p_K`

is positive and unbiased for the finite-grid discrete-minus-continuous correction. Indeed, averaging over `K` cancels `p_K`, and multiplying the proposal by `L_K` recovers the ordinary reflected skeleton density on every admissible sign pattern. No sign-pattern rejection remains.

**Sequential truncation is not the full bridge law conditioned on `E_k`.** Future sign restrictions change the current transition law; the path-dependent product `L_k` is exactly the correction for omitting that look-ahead. Treating `L_k` as the probability of `E_k` would be wrong.

With only maturity monitored, there is a single category and the result is `gq`. With one interior date, the two truncation probabilities are constants. Choosing `p_k` equal to those probabilities merely reconstructs the original reflected normal draw; conditioning the signs alone provides no improvement in that case. The analytic integration below is stronger.

## 2. What can and cannot be claimed about variance

For fixed endpoints, define `U_k=L_kW_k`, `μ_k=E_{h_k}[U_k]`, and `ν_k=E_{h_k}[U_k²]`. Then

`E[R]=gq Σ_k μ_k`,

`E[R²]=g²q² Σ_k ν_k/p_k`.

The optimal fixed category probabilities are `p_k∝sqrt(ν_k)`, yielding second moment `g²q²(Σsqrt(ν_k))²`. Probabilities proportional to the component means are optimal only if the component weights have no internal variance. Estimate tuning quantities on independent pilot seeds and freeze them before validation.

There is **no unconditional variance improvement** from the simple sequential-truncation construction. Since `L_kW_k<=1`, the weight is bounded by `gq/p_k`, which can exceed the original bound `gq`. Very small category probabilities can dominate variance. Relative to the original reflected second moment, the new integrand on `E_k` acquires the factor `L_k/p_k`; this factor is not necessarily at most one.

For comparison, suppose one could sample exactly from the full Gaussian bridge conditioned on `E_k`, and knew `P(E_k)`. Choosing `p_k=P(E_k)/P(E)`, where `E=∪E_k`, would give the estimator `gq P(E) W`. Its second moment is `P(E)` times the original reflected second moment. That improvement requires the joint sign probabilities and look-ahead conditional sampler, not just one-dimensional truncation.

The straightforward sampler always generates nearly every interior node, each requiring normal-tail probabilities and a truncated-normal transform. The original sampler can stop early on a failed sign pattern. Eliminating zeros can therefore increase both runtime and variance. Enumerating all `k` removes category noise but costs `O(n²)` transition work with straightforward independent conditional paths, versus `O(n)` for one selected pattern. Reusing work does not automatically turn this into a linear-cost algorithm.

## 3. Integrating the last interior observation exactly

Suppose the last interior date is `u`, the current sampled date is `t<u`, and the terminal date is `T`. Set `H_t=T-t`, `θ=(u-t)/H_t`, and `d²=σ²H_tθ(1-θ)`.

If the sign change already occurred, the current value `x<0` is in the negative phase. The remaining finite survival weight is simply

`N_last(x)=Φ(-[(1-θ)x-θb]/d)`.

If the current value `x>0` is still in the positive phase, the final interior observation can either be negative, ending the prefix, or positive, contributing one continuous-survival factor before the terminal sign change. Define

`m=(1-θ)x-θb`, `h=((1-θ)x+θb)/d`,

`κ(x)=1-0.5 exp(-m²/(2d²)) erfcx(h/√2)`.

Then `κ(x)` is the exact integral of both alternatives. It lies in `[1/2,1]` and has a stable closed form. This is the two-date oracle applied to the remaining bridge.

A practical category sampler can merge the last two categories, `K=n-1` and `K=n`. Its categories are the earlier first-negative dates plus “all sampled prefix nodes through `n-2` positive.” For an earlier category, truncate only through date `n-2`, then multiply by `N_last`. For the merged category, truncate positively only through date `n-2`, retain its prefix survival factors, then multiply by `κ`. Divide by the probability of the selected category as before. This exactly sums the last two sign choices, eliminates their categorical distinction, and removes the final normal draw. If there is only one interior date, it eliminates all conditional Monte Carlo variance.

If one insists on keeping the original categories separate, the last negative-node integral is `α^-`, and the last positive-node integral is

`β=Φ(m/d)-exp(2xb/(σ²H_t)) Φ(-h)`.

The combined `α^-+β=κ` is numerically preferable. Evaluating `β` by naive subtraction can lose accuracy near the barrier; use stable normal-tail differences or positive quadrature.

## 4. Summing every category and a survival-kernel alternative

All categories can be integrated through two backward functions. Let `N_i(x)` for `x<0` be the probability that the remaining interior observations stay negative. Let `P_i(x)` for `x>0` be the remaining weighted probability of an admissible single sign change, including positive-prefix continuous survival. At the last interior date, both functions equal one because only the fixed negative terminal node remains. Earlier dates satisfy

`N_i(x)=∫_{y<0} f_{i+1}(y|x) N_{i+1}(y) dy`,

`P_i(x)=∫_{y<0} f_{i+1}(y|x) N_{i+1}(y) dy`

`       +∫_{y>0} f_{i+1}(y|x) [1-exp(-2xy/(σ²Δt))] P_{i+1}(y) dy`.

Thus `P_0(a)` sums every `K` and every hidden-crossing weight; the correction is `gqP_0(a)`. These are one-dimensional integral recursions, but there is generally no elementary closed form for an arbitrary grid. Numerical quadrature offers deterministic smoothing with an explicitly measured integration error. Calling an approximate recursion exact would introduce an unreported bias. An exact look-ahead sampler based on these functions would make the endpoint-conditional weight constant, but requires solving essentially the conditional pricing problem first.

An intermediate alternative incorporates only the next-step survival factor into the proposal. In the positive phase, use the density proportional to

`f(y|x) [1(y<0) + (1-exp(-2xy/(σ²Δt))) 1(y>0)]`.

Its normalization is `κ(x)` above for the next observation and the fixed terminal endpoint. In the negative phase, use the ordinary negative-truncated transition, with normalization `α^-(x)`. Multiplying these normalizations produces an exact positive estimator bounded by `gq`, without explicitly sampling a first-negative category. This is a one-step survival construction on the reflected process, with a positive-prefix killed transition.

Sampling the positive-phase density requires inversion of a piecewise CDF involving differences of normal tails, or an additional rejection/integration method. It is more expensive than an ordinary truncated normal. It also gives no automatic variance ordering against the full-grid control residual.

## 5. Greeks: smoother is not the same as finite-variance derivatives

For the fixed-category truncated sampler, all nodes have their prescribed signs for every valid parameter value. Inverse truncated-normal transforms and prefix survival weights are differentiable away from degenerate variances and numerical tail failures. This removes the original sampled sign indicators.

Keep `p_k` **fixed across the differentiation neighborhood**, with positive support for every category. Drawing `K` by a parameter-dependent inverse discrete CDF introduces parameter jumps. Ignoring the derivative of that sampling law gives an invalid pathwise Greek. Alternatives are fixed proposal probabilities, summing categories, or an appropriate likelihood-score treatment; the last option can itself have high variance.

Analytically integrating the last interior observation removes another branch and one latent normal. It does not remove the terminal call-payoff kink, the endpoint barrier cutoff, changes in the monitoring schedule, or inverse-tail conditioning. Establish pathwise derivative validity and second-moment bounds for the specific Greek; common-random-number bump agreement alone is not a proof.

The survival-kernel alternative has an additional subtlety. Its positive-side density vanishes linearly at zero, while the negative-side density generally has a nonzero limit. Its combined inverse CDF is continuous, but its positive-side derivative can scale like `1/y` near zero as a parameter moves the probability mass on either side. A downstream weight with a nonzero boundary derivative can therefore have a logarithmically divergent derivative second moment: density `O(y)` times squared derivative `O(1/y²)`. This is a possible failure mechanism, not a universal divergence assertion. Extra analytic integration or a different derivative estimator is needed before calling that construction stable for Greeks.

Standard ordinary one-step survival conditions each actual log-price observation to remain positive and multiplies the corresponding truncation probabilities. It directly estimates the discrete option price. Subtracting an analytic continuous price then gives a correction estimator that can be signed; the reflected construction instead allocates simulation to continuous-hit paths and preserves a positive correction. Neither property alone establishes a variance-cost advantage. Compare the ordinary survival price estimator, the strong full-grid continuous control residual, and the reflected conditional estimators on the same contracts and Greek targets.

## 6. Rare-event numerical requirements

- For a negative truncated normal, use the lower-tail probability `u Φ(-m/d)` and an inverse lower-tail transform. For a positive truncated normal, use upper-tail probability `u Φ(m/d)` and an inverse survival transform. Never form `1-small_tail` merely to pass it to an ordinary inverse CDF.
- Carry tiny truncation probabilities and their products in logs. A log-CDF and a normal inverse supporting log probabilities are needed when probabilities underflow. Multiplying tiny probabilities in FP64 and then inverting zero silently produces infinite samples.
- Evaluate prefix survival with `-expm1(-z)` and stable logarithms. Combine `log(g)+log(q)+log(L)+log(W)-log(p)` before exponentiation when separate factors would overflow or underflow.
- An algebraically positive or negative truncated sample can round to zero through cancellation in `m+d z`. Record and resolve these cases with more accurate arithmetic or a documented approximation; silently forcing the sign with an absolute value or a fixed nudge changes the distribution.
- Keep category probability floors fixed and report them as proposal choices, not probability approximations. They do not bias the importance sampler when the actual chosen `p_k` is used in the weight.
- Assign the terminal reflected node exactly `-b`; do not run a final zero-variance normal transform. Reject collapsed monitoring intervals before simulation.

## 7. Terminal image importance sampling

Let the actual log-distance endpoint density be `f_{a+μT,v}(b)`, where `v=σ²T` and `μ=r-dividend-σ²/2`. The exact identity is

`f_{a+μT,v}(b) q(a,b) = c f_{m,v}(b)`,

`c=exp(-2μa/σ²)`, `m=-a+μT`.

For a call with strike `K>0`, let `L=max(0,log(K/H))`, `D=exp(-rT)`, and `z_1=(m+v-L)/sqrt(v)`. Choose `b` from `Normal(m+v,v)` truncated above `L`. Its asset tilt gives the exact estimator

`R=C [1-(K/H)exp(-b)] W`,

`C=D c H exp(m+v/2) Φ(z_1)`.

Here `W` can be the original reflected weighted indicator, or another unbiased estimator of its endpoint-conditional expectation. For an original or bounded survival-kernel weight, `0<=R<=C`. A fixed-category importance weight need not preserve this bound.

Compute the payoff factor as `-expm1(log(K/H)-b)` and the constant entirely in logs. This removes terminal zero-payoff draws and the separately varying factor `gq`. It remains an importance sampler, not a proof of lower variance: the remaining conditional survival changes with `b`.

The exact payoff-tilted image density is proportional to `(H exp(b)-K) f_{m,v}(b) 1(b>L)`. Its normalizing integral is

`J(m)=H exp(m+v/2) Φ(z_1) - K Φ((m-L)/sqrt(v))`.

Using it gives `R=M W`, with `M=D c J(m)`. Rejection from the asset-tilted proposal, accepting with probability `1-(K/H)exp(-b)`, is exact. Its acceptance probability is `η=M/C`, and expected proposal count is `C/M`. Deep out-of-the-money settings can make this expensive. The difference defining `J` needs stable tail arithmetic or positive integration; naive subtraction can erase a small positive value.

Rejection also changes the accepted random index discontinuously under parameter bumps. An accurate monotone inverse CDF of the payoff-tilted density is preferable for pathwise differentiation, although its boundary conditioning still needs examination. Asset-tilted truncated-normal sampling is a simpler first experiment.

Fair comparison requires care. Under this same terminal proposal, the strong full-grid residual contains a likelihood factor proportional to `1/q`: in the asset-tilted case it is

`C [1-(K/H)exp(-b)] I(A) [1-∏(1-q_j)]/q`.

That factor can increase its conditional variance. Report both a common-terminal-proposal comparison and each estimator under its own suitable proposal; comparing only an optimized reflected proposal against a poorly matched baseline would not establish an algorithmic improvement. In general the terminal proposal minimizing second moment is proportional to the original endpoint density times the square root of the estimator's conditional second moment. The image payoff tilt drops the remaining reflected conditional second-moment factor and is not universally optimal.

## 8. Scope beyond a single call

For many scalar contracts, linearity permits portfolio values and Greeks by summing contract estimators, with shared randomness where useful. Fixed category probabilities and common truncated-normal uniforms can support smooth bump comparisons. Different strikes have different terminal tilt distributions, however; separate strike-specific simulations may give up the reuse of one common path across the portfolio. A mixture proposal over strikes is possible with its full likelihood ratio and adds a new variance-cost choice. Correlated multi-asset barriers or payoffs require the correct joint path law; multiplying scalar weights is not a valid extension.

Stochastic volatility does not generally preserve this reflection identity. Conditional on an independent volatility path, the price has a Brownian representation in integrated-variance time, but its deterministic conditional drift need not be linear in that time; this becomes a moving-boundary bridge problem. One tractable special case has zero carry, no price-volatility correlation, and `X_t=a-0.5 A_t+W_{A_t}`: conditional on the variance path and endpoint, the drift cancels, and the scalar construction applies at monitoring times `A_t`. Nonzero constant carry adds a term proportional to calendar time that is usually not proportional to `A_t`. Correlated volatility also contributes a path-dependent conditional mean. Neither case permits simply replacing `σ²T` with integrated variance in the existing formulas.

## 9. A genuine conditional efficiency regime: two dates, distant barrier

For a single midpoint plus maturity, fix `a=b=d>0`, write `v=σ²T`, `δ=d/sqrt(v)`, and `q=exp(-2δ²)`. Divide both correction estimators by their fixed endpoint payoff `g`. The strong full-grid residual is

`F/g=(2 exp(-4dX/v)-exp(-8dX/v)) 1(X>0)`, `X~Normal(d,v/4)`.

Its exact second moment is

`E[(F/g)²]=4Φ(-2δ)-4exp(6δ²)Φ(-4δ)+exp(16δ²)Φ(-6δ)`

` =q[2erfcx(√2δ)-2erfcx(2√2δ)+0.5erfcx(3√2δ)]`.

The second expression avoids large exponentials multiplying tiny tails. The mean of both estimators is `q-Φ(-2δ)`. The reflected variance is exactly

`Var(R/g)=q²[J_2-J_1²]`,

`J_1=0.5erfcx(√2δ)`, `J_2=0.5erfcx(2√2δ)`.

Using the normal Mills-ratio expansion as `δ→∞` gives

`Var(F/g) ~ 7q/[6δ sqrt(2π)]`,

`Var(R/g) ~ q²/[4δ sqrt(2π)]`,

`Var(F)/Var(R) ~ 14/(3q)`.

Thus there is an exponentially strong **endpoint-conditional** variance advantage in this specific coarse-monitoring, distant-barrier regime. This is a substantive theoretical property, but not a full-grid or unconditional dominance theorem. It does not directly imply performance at many monitoring dates. Both midpoint estimators have constant per-path work, while actual implementation constants still need measurement.

Unconditional variance includes the common term `Var(E[correction|b])`; this can mask a conditional advantage. However, if the reflected estimator has larger unconditional variance under identical endpoint sampling, its averaged inner variance is also larger. Endpoint variation cannot reverse the sign of that difference. Variance-times-cost losses can additionally come from runtime.

## 10. An analytic endpoint control available to both estimators

Under original endpoint sampling, define `G=g(b)q(a,b)1(b>0)`, with the payoff zero outside its support. Its expectation is exactly the image-call mass `M=DcJ(m)` above. Therefore

`R_controlled=R-β(G-M)`

is unbiased for every fixed coefficient `β`. The unit coefficient has the useful reflected form

`R_controlled=M-G(1-W)`.

When `W` is usually near one, this estimates a small missing mass around an analytic anchor. It need not preserve nonnegative realized correction values. Coefficients fitted from the same pricing sample can introduce finite-sample bias; use an independent pilot or a documented cross-fitting procedure.

This control is also available to the strong full-grid residual. Since both methods have the same conditional mean given `b`, they have the same covariance with any endpoint-only control. In particular, their optimal coefficient `Cov(estimator,G)/Var(G)` is identical under identical endpoint sampling, and the optimal endpoint control subtracts the same absolute variance from both. A benchmark should apply it to both methods when assessing additional algorithmic value. Terminal importance sampling is a separate change of measure that can alter the average conditional-variance comparison.

## Research priority

The lowest-complexity extension is terminal asset-tilt importance sampling, followed by exact last-interior integration. Fixed-category sign truncation is a legitimate positive correction sampler and a plausible Greek experiment, but its inverse probability weights and extra CDF work need measured justification. The survival-kernel construction offers bounded weights at the cost of harder sampling and a derivative-variance hazard. None of these identities alone demonstrates a field-level contribution.

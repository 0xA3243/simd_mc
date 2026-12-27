# Reflected crossing-conditioned discrete-barrier correction

## Research intent

Discover and validate a meaningful advancement in exotic barrier pricing. Initial scalar GBM is a falsification testbed, not a sufficient claim of contribution. Existing production files are untouched. Mathematical exactness below is in real arithmetic with ideal random variates; numerical error must be separately measured. No novelty is claimed without checking closest literature.

## Target and established baseline

Let X_t=log(S_t/H) follow Brownian motion with constant drift and volatility sigma, start a>0, terminal b, and prescribed discrete monitoring dates including T. Zero rebate; equality at a monitoring date knocks out. Conditional on endpoints, the drift drops out. Let g be the nonnegative discounted terminal payoff, A the indicator all actual monitored X values are positive, and C the event the continuous path crosses zero.

For b>0, q=P(C|a,b)=exp(-2ab/(sigma^2 T)); s=1-q. For b<=0 both discrete and continuous knockout payoffs vanish. The desired price is

`V_discrete = V_continuous + E[g * 1(A and C)]`.

The established full-grid continuous control residual samples the ordinary a-to-b bridge at every monitoring date, sets zero if any value is nonpositive, otherwise returns `g * (1-product_j(1-q_j))`, with q_j the continuous crossing probability in each fully observed interval. This is the strong baseline, not the same as a coarse-skeleton crossing-conditioned fine-grid simulation.

## Reflection construction

Sample B as an ordinary Brownian bridge from a>0 to -b<0. Let tau be its first continuous hit of zero. Reflect B after tau: X_t=B_t before tau and X_t=-B_t after tau. Reflection principle gives the a-to-b bridge conditional on C. No rare-event rejection is needed.

To evaluate A on a finite grid, tau need not be sampled exactly. While sampled B endpoints remain positive, test hidden continuous crossings in each interval with probability exp(-2*B_prev*B_curr/(sigma^2*dt)). After the first hit, flip subsequent B observations. A nonpositive B observation guarantees a hit already occurred. Return `g*q*A_reflected`.

## Integrating the hidden crossing coins

Given a sampled B skeleton, let k be its first nonpositive monitored node (it exists because B_T=-b). A_reflected can hold only when all nodes after k are negative: a return to a nonnegative observed value gives a zero contribution. Before k, no hidden continuous hit is allowed; its conditional probability is

`W_prefix = product_{j<k}(1-exp(-2*B_{j-1}*B_j/(sigma^2*dt_j)))`.

No survival factor is applied to the sign-changing interval. Conditional segment bridges are independent, so the weighted estimator is

`R_reflected = g*q*W_prefix*1(all sampled B nodes from k onward are negative)`.

It is nonnegative, bounded by g*q, and unbiased for the discrete-minus-continuous correction. Exact-zero internal observations contribute zero because touching the barrier knocks out. Evaluate survival factors using -expm1(-z) and products/log products with underflow tracked. Stop only on a mathematically zero payoff, not a small-weight heuristic.

## Conditional moments and limits

Let r=P(A|a,b). Before integrating crossing coins, conditional E[R]=g(r-s), E[R^2]=g^2*q*(r-s). The conditional second moment of g*(A-s) is larger by g^2*s*(1-r). Integrating the hidden-hit coins cannot increase variance. This does NOT prove domination over the established full-grid conditional continuous control residual; both must be measured fairly. Sign-pattern indicators still cause discontinuities, so stable Greeks require more work.

For one monitoring date, W=1, R=g*q. For a single intermediate midpoint plus T, ordinary bridge midpoint is Normal((a+b)/2, sigma^2*T/4), hence r=Phi((a+b)/(sigma*sqrt(T))). This gives a non-MC conditional expectation oracle for the reflected estimator: E[qW]=r-1+q. In the reflected bridge the midpoint has mean (a-b)/2 and the same variance; W=1 when midpoint<0, otherwise W=1-exp(-4*a*midpoint/(sigma^2*T)).

## Implementation and statistical requirements

Standalone C++ strict FP64 reference, no fast-math. Standard Philox4x32-10 with known-answer checks; open uniforms; clearly separated seed/path/node/purpose identities. Normal transforms and exact bridge transition must be explicit. Fixed-budget validation with independent replicates, no tuning on validation seeds. Record actual cost, variance times cost, and confidence coverage. CPU and GPU comparison need distinguish identical raw uniforms from different floating-point/normal transforms.

Continuous down-and-out analytical reference can be obtained from the killed lognormal transition density and validated by independent quadrature. Use correct branch lower=max(log(K/H),0) for calls, preserve dividends/discounting, and handle sigma=0/T=0 separately. Tests include H above/below K and barrier initially touched.

Next promising extensions: decompose a coarse skeleton by the last interval with a continuous hit, condition only that interval and integrate later continuous-safe intervals; smooth the unique reflected sign change by conditional sampling; handle multi-asset union events with proper correlation rather than multiplying marginal survival probabilities. These remain hypotheses.

# Supported products

Include `<simd_mc/simd_mc.hpp>` for the pricing APIs below.

| Contract | Built-in route | Scope |
|:--|:--|:--|
| European vanilla call or put | `price(models::GBM, barriers::None, payoffs::Call/Put, config)` | Single asset, terminal payoff. |
| American vanilla call or put | `lattice::price_american` | Single asset, exercise at each lattice time node. Deterministic approximation subject to lattice discretization and convergence. |
| Single-barrier knock-out call or put | `price` with `barriers::DownAndOut` or `UpAndOut` | Discrete observations on an evenly spaced simulation grid, including initial spot; touching the barrier knocks out. No rebate. |
| Double-barrier knock-out call or put | `price` with `barriers::DoubleKnockOut` | Discrete grid including initial spot and maturity; touching either barrier knocks out. No rebate. |
| Continuously monitored single-barrier knock-out | `price` with `DownAndOutBridge` or `UpAndOutBridge` | GBM Brownian-bridge crossing correction between grid points; set the barrier's `vol` consistently with the model. No rebate. |
| Down-and-out call, closed form | `analytic::down_and_out_call` | Continuous monitoring, no rebate; `down_and_out_call_bgk` approximates discrete monitoring with the BGK shift. |
| Knock-in call or put | `price_knock_in` with the matching knock-out barrier | Single up/down (discrete or bridge), or double discrete; exact analytic GBM vanilla less simulated zero-rebate knock-out. |
| Worst-of Phoenix | `structured::Phoenix` and `structured::price`; two-asset `structured::simd::price_phoenix` | Scheduled coupon, autocall and maturity principal rules described below. |
| Rainbow option | `structured::Rainbow` and `structured::price`; two-asset `structured::simd::price_rainbow` | Best-of or worst-of performance, call or put, one maturity observation and optional deferred payment. No principal repayment. |

For knock-in parity, an analytical vanilla value minus a simulated knock-out retains the latter's sampling uncertainty and numerical error. Rare knock-ins can have substantial relative sampling noise and cancellation error. BGK approximation error can grow near the barrier or with sparse monitoring. See the [API overview](api.md) for the formulas and configuration.

`price_conditional_last_step` integrates the final GBM transition for discrete single-barrier European calls and puts. `price_batch` shares GBM paths across discrete up/down knock-out call/put quotes with the same initial spot, maturity and grid. `price_batch_compact` offers the same contracts with lane reuse after all quotes on a path have knocked out. Optional weights produce a portfolio estimate that accounts for covariance between quotes.

## Structured pricing limits

Each call takes one built-in product type and exactly two GBM assets with
two positive reference spots. Single-asset structured pricing, wider baskets
and custom structured payoffs are unsupported. Single-asset barrier policies
have a separate [extension interface](../how-to/add-a-model-or-payoff.md).

| Request | Current behaviour |
|---|---|
| Phoenix notes with identical observations but different payment dates | Rejected. Both time vectors must match across quotes. [Issue #9](https://github.com/bsandham/simd_mc/issues/9) tracks per-quote payment dates. |
| Rainbow options with different maturity or payment times | Rejected. Both times must match across quotes. |
| Three-asset best-of or worst-of Rainbow | Rejected. [Issue #10](https://github.com/bsandham/simd_mc/issues/10) tracks three-asset SIMD pricing. |
| Phoenix with one zero-volatility leg | Fixed and net pricing compute the known leg at setup and simulate the other leg. Compact pricing rejects the sheet. |
| Phoenix with two zero-volatility legs | Fixed and net pricing evaluate known cashflows once in double precision. Compact pricing rejects the sheet. |
| Phoenix spot delta or seasoned valuation | Both use fixed paths. Compact [spot delta](https://github.com/bsandham/simd_mc/issues/4) and [lifecycle pricing](https://github.com/bsandham/simd_mc/issues/3) are open requests. |

You can submit separate sheets grouped by schedule. Each sheet has its own
reference quote, so the API gives no paired standard error across sheets.
Never change contractual dates to make two quotes fit a shared grid.

## Phoenix and rainbow details

Phoenix compares the worst spot/reference-spot ratio with each scheduled
coupon and autocall barrier using `>=`. Rates are fractions of notional and
payment dates may follow observations. A qualifying coupon is paid independently
of principal. Unpaid memory expires on termination.

| Variant | Terms and payoff |
|:--|:--|
| Periodic coupons | Set `memory` for missed coupon accrual. Zero rates give no coupons and zero coupon barriers give unconditional coupons. |
| Autocall schedule | Increasing or decreasing barriers express step-up or step-down schedules. Zero disables call on that date. |
| Call premium | `autocall_premium_rates` is empty or has one finite nonnegative rate per observation. A call pays notional times one plus the rate. Disabled calls ignore their rates. |
| Maturity cliff | With no buffer, principal is notional at or above `downside_barrier` and notional times worst performance below it. Zero gives capital protection. |
| Maturity buffer | With `downside_barrier` zero, set `maturity_buffer` to `BufferedPrincipal{buffer, participation}`. Principal is `notional * max(0, 1 - participation * max((1 - buffer) - worst, 0))`. Buffer is in `[0, 1]` and participation is finite and positive. |

Call principal overrides maturity principal at a final-observation call. The
premium schedule can express Athena-style or elapsed-time snowball premiums,
subject to the actual issuer terms. Periodic memory coupons have separate rules.
Call `reset()` before each new path, then observe the product in schedule order
until termination. See [structured product pricing](../structured_products.md)
for a compact pricing example and validation details.

Rainbow pays notional times the positive part of best or worst performance minus strike for a call, or strike minus that performance for a put. Performance is spot divided by reference spot. See [structured product pricing](../structured_products.md) for terms, examples, validation and shared-path results.

For seasoned Phoenix notes, `structured::price_phoenix_lifecycle` and its `structured::simd` counterpart replay historical fixings and include discounted known unpaid cashflows alongside simulated future cashflows. Observations on the valuation date are historical and payments on that date are settled. Supply business-day-adjusted dates. See [Phoenix lifecycle valuation](../phoenix-lifecycle.md).

`structured::spot_delta` calculates central finite-bump spot delta using paired paths with fixed contractual reference spots. It requires a two-asset built-in product and a bump distinguishable in SIMD precision. Use `structured::simd::spot_delta` to pass terms directly. The reported standard error measures sampling uncertainty. Estimates for discontinuous triggers can also be sensitive to the bump size.

## Model and extension boundaries

GBM uses constant rates, dividend yields and volatilities. Structured
pricing also assumes constant correlation. Stochastic volatility requires
a different model. Asian and lookback contracts require additional path state.

Phoenix uses worst-of performance. Weighted or best-of Phoenix baskets,
continuous protection monitoring, separate coupon and call fixings, terminal
averaging and upside participation are outside the implemented payoff.
Calendar generation, holiday adjustment, issuer credit and funding remain
[production gaps](../production-roadmap.md).

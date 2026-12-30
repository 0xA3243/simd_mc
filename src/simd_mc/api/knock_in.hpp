#pragma once
/// Knock-in via vanilla minus zero-rebate knock-out parity.
#include "builder.hpp"
#include "../core/finite.hpp"
#include "../barriers/double_knock_out.hpp"
#include <cmath>
#include <bit>
#include <cstdint>
#include <stdexcept>
#include <limits>
#include <type_traits>

namespace simd_mc {

// Explicit opt-in: eligible policies must knock out exactly on the event that
// activates the corresponding knock-in and must have zero rebate.
template <typename Barrier> struct knock_in_barrier_eligible : std::false_type {};
template <barriers::Direction Dir, bool Bridge>
struct knock_in_barrier_eligible<barriers::SingleBarrier<Dir, Bridge>> : std::true_type {};
template <>
struct knock_in_barrier_eligible<barriers::DoubleKnockOut> : std::true_type {};

namespace detail {
template <typename Barrier>
void validate_knock_in_barrier(const Barrier& barrier, models::GBM) { barrier.validate(); }
template <barriers::Direction Dir, bool Bridge>
void validate_knock_in_barrier(const barriers::SingleBarrier<Dir, Bridge>& barrier, models::GBM model) {
    if (!finite(barrier.level) || barrier.level <= 0)
        throw std::invalid_argument("knock-in: invalid barrier level");
    if constexpr (Bridge) {
        if (!finite(barrier.vol) || barrier.vol != model.volatility)
            throw std::invalid_argument("knock-in: bridge and model volatilities must match");
    }
}
template <typename Barrier>
void validate_knock_in_step(models::GBM model, const Barrier&, SimConfig cfg) {
    const float dt = cfg.dt();
    if (!finite(dt) || dt < std::numeric_limits<float>::min())
        throw std::invalid_argument("knock-in: timestep outside float range");
    model.set_timestep(dt);
    if (!finite(model.drift_per_step) ||
        !finite(model.vol_sqrt_dt) ||
        (model.volatility > 0 && model.vol_sqrt_dt < std::numeric_limits<float>::min()))
        throw std::invalid_argument("knock-in: GBM step outside float range");
}
template <barriers::Direction Dir, bool Bridge>
void validate_knock_in_step(models::GBM model, const barriers::SingleBarrier<Dir, Bridge>& barrier, SimConfig cfg) {
    validate_knock_in_step<barriers::SingleBarrier<Dir, Bridge>>(model, barrier, cfg);
    if constexpr (Bridge) {
        if (model.volatility > 0) {
            const float variance = barrier.vol * barrier.vol * cfg.dt();
            if (!finite(variance) || variance < std::numeric_limits<float>::min())
                throw std::invalid_argument("knock-in: bridge variance outside float range");
        }
    }
}
inline double knock_in_normal_cdf(double x) {
    return .5 * std::erfc(-x / std::sqrt(2.));
}

template <payoffs::OptionType Type>
double knock_in_vanilla(models::GBM model, payoffs::European<Type> payoff, SimConfig cfg) {
    const double s = cfg.initial_spot, k = payoff.strike, t = cfg.T;
    const double growth = static_cast<double>(model.risk_free_rate) - model.dividend_yield;
    const double sigma = model.volatility;
    const double discount = cfg.discount_factor();
    const double forward = s * std::exp(growth * t);
    if (t == 0 || sigma == 0 || k == 0) {
        if constexpr (Type == payoffs::OptionType::Call)
            return discount * std::max(forward - k, 0.0);
        else return discount * std::max(k - forward, 0.0);
    }
    const double stdev = sigma * std::sqrt(t);
    const double d1 = (std::log(s / k) + (growth + .5 * sigma * sigma) * t) / stdev;
    const double d2 = d1 - stdev;
    if constexpr (Type == payoffs::OptionType::Call)
        return discount * (forward * knock_in_normal_cdf(d1) - k * knock_in_normal_cdf(d2));
    else return discount * (k * knock_in_normal_cdf(-d2) - forward * knock_in_normal_cdf(-d1));
}

} // namespace detail

/// The returned standard error is that of the KO estimator. The analytic
/// vanilla is exact for continuous GBM; the KO engine evolves float-valued GBM,
/// so parity also inherits its floating-point discretization error. Negative
/// estimates are possible from Monte Carlo noise and are not clipped.
/// GBM's rate determines drift; SimConfig's rate determines discounting.
template <typename Barrier, payoffs::OptionType Type>
    requires knock_in_barrier_eligible<Barrier>::value
SimulationResult price_knock_in(models::GBM model, Barrier barrier,
                                payoffs::European<Type> payoff, SimConfig config) {
    // Match price()/price_batch(): a bad config throws rather than silently
    // pricing nothing. Checked before the initially-dead and T == 0
    // shortcuts below, which are supported cases but not a licence to skip
    // validation. (config.validate() itself cannot be used: it rejects
    // T == 0, which knock-in supports as an expired contract.)
    if (config.n_paths <= 0)
        throw std::invalid_argument("knock-in: n_paths must be positive");
    if (config.n_steps <= 0)
        throw std::invalid_argument("knock-in: n_steps must be positive");
    if (config.n_threads < 0)
        throw std::invalid_argument("knock-in: n_threads must not be negative");
    if (config.compaction_threshold < 0)
        throw std::invalid_argument("knock-in: compaction_threshold must not be negative");
    if (!detail::finite(config.initial_spot) ||
        !detail::finite(payoff.strike) ||
        !detail::finite(model.risk_free_rate) ||
        !detail::finite(model.dividend_yield) ||
        !detail::finite(model.volatility) ||
        !detail::finite(config.T) ||
        !detail::finite(config.risk_free_rate) ||
        !(config.initial_spot > 0) || !(payoff.strike >= 0) ||
        !(model.volatility >= 0) || !(config.T >= 0))
        throw std::invalid_argument("knock-in: invalid spot, strike, volatility or maturity");
    // Fast-math can flush a positive subnormal maturity to zero before dt
    // is formed; inspect its representation before the zero-time shortcut.
    const auto time_bits = std::bit_cast<std::uint32_t>(config.T) & UINT32_C(0x7fffffff);
    if (time_bits != 0 && time_bits < UINT32_C(0x00800000))
        throw std::invalid_argument("knock-in: maturity outside float range");
    detail::validate_knock_in_barrier(barrier, model);
    const double discount = config.discount_factor();
    if (!detail::finite(discount) || discount <= 0)
        throw std::invalid_argument("knock-in: unusable discount factor");
    const double vanilla = detail::knock_in_vanilla(model, payoff, config);
    if (!detail::finite(vanilla) || !detail::finite(vanilla / discount))
        throw std::invalid_argument("knock-in: vanilla value is not finite");
    if (!barrier.initially_alive(config.initial_spot))
        return {.price = vanilla, .paths_simulated = config.n_paths,
                .welford_mean = vanilla / discount, .discount_factor = discount};
    if (config.T == 0)
        return {.paths_simulated = config.n_paths, .discount_factor = discount};
    detail::validate_knock_in_step(model, barrier, config);
    if constexpr (std::is_same_v<Barrier, barriers::DownAndOutBridge> ||
                  std::is_same_v<Barrier, barriers::UpAndOutBridge>) {
        // With zero diffusion the GBM path is monotone. The initial spot
        // survived, so only the terminal spot can establish a crossing.
        if (model.volatility == 0) {
            const double growth = double(model.risk_free_rate) - model.dividend_yield;
            const double terminal = config.initial_spot * std::exp(growth * config.T);
            if (!detail::finite(terminal) || terminal <= 0)
                throw std::overflow_error("knock-in: deterministic spot out of range");
            const bool hit = std::is_same_v<Barrier, barriers::DownAndOutBridge>
                ? terminal <= barrier.level : terminal >= barrier.level;
            const double value = hit ? vanilla : 0.0;
            return {.price = value, .paths_simulated = config.n_paths,
                    .welford_mean = value / discount, .discount_factor = discount};
        }
    }
    auto result = price(model, barrier, payoff, config);
    if (!detail::finite(result.price) || !detail::finite(result.std_error) ||
        !detail::finite(result.welford_mean) || !detail::finite(result.welford_m2))
        throw std::overflow_error("knock-in: KO result outside float range");
    result.price = vanilla - result.price;
    result.welford_mean = vanilla / discount - result.welford_mean;
    return result;
}
} // namespace simd_mc

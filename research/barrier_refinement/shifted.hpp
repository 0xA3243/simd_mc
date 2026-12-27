#pragma once
#include "core.hpp"

namespace barrier_research {
namespace shifted_detail {
inline double control_barrier(const Contract& c,double shift_factor) {
  detail::validate(c);
  if (!std::isfinite(shift_factor) || shift_factor<0)
    throw std::invalid_argument("shift factor must be finite and nonnegative");
  if (shift_factor==0 || c.volatility==0 || c.maturity==0) return c.barrier;
  const double delta=shift_factor*c.volatility*std::sqrt(c.maturity/c.steps);
  const double h=c.barrier*std::exp(-delta);
  if (!std::isfinite(delta) || !(h>0) || !std::isfinite(h))
    throw std::invalid_argument("shifted barrier is outside representable range");
  return h;
}
inline double log_segment_survival(double x,double y,double variance,Work& work) {
  ++work.crossing_evals;
  // Long-double scaling avoids a spurious overflowing numerator when the final
  // FP64 argument is representable. The probability still has FP64 range.
  const double z=static_cast<double>(2.L*x*y/variance);
  return detail::log_survival(z);
}
} // namespace shifted_detail

// Unit-coefficient conditional continuous-price control for the discrete down-
// and-out call. The returned signed residual estimates V_discrete(H)-V_cont(Hc),
// Hc=H exp(-shift_factor*sigma*sqrt(T/M)); add V_cont(Hc), not V_cont(H).
// This is the down-barrier analogue of Dingeç's thesis (4.14)-(4.16), Figure 4.5.
// Endpoint-first sampling additionally integrates the unsampled bridge suffix
// once a contractual monitoring date fails. No small-weight truncation is used.
inline Sample sample_shifted(const Contract& c,double shift_factor,
                             std::uint64_t seed,std::uint64_t path) {
  const double hc=shifted_detail::control_barrier(c,shift_factor);
  // Delegate exactly, including RNG identities, floating arithmetic and work.
  if (hc==c.barrier) return sample(c,Method::bridge_cv,seed,path);
  Sample out;
  Contract control=c; control.barrier=hc;
  if (c.spot<=c.barrier) {
    out.value=-continuous_call(control);
    if (!std::isfinite(out.value)) throw std::overflow_error("nonfinite shifted baseline");
    return out;
  }
  const double a=std::log(c.spot/c.barrier),delta=std::log(c.barrier/hc);
  const double v=c.volatility*c.volatility*c.maturity,vd=v/c.steps;
  const double mu=c.rate-c.dividend-.5*c.volatility*c.volatility;
  if (!std::isfinite(a) || !std::isfinite(delta) || !std::isfinite(a+delta) ||
      !std::isfinite(v) || !(vd>0) || !std::isfinite(mu*c.maturity))
    throw std::invalid_argument("shifted simulation is outside representable range");
  const double b=a+mu*c.maturity+std::sqrt(v)*detail::normal(seed,path,0,detail::terminal,out.work);
  if (!std::isfinite(b) || !std::isfinite(b+delta))
    throw std::overflow_error("nonfinite shifted endpoint");
  if (b<=-delta) return out;
  const double g=std::exp(-c.rate*c.maturity)*std::max(c.barrier*std::exp(b)-c.strike,0.0);
  if (!std::isfinite(g)) throw std::overflow_error("nonfinite shifted payoff");
  if (g==0) return out;
  if (b<=0) {
    const double log_s=shifted_detail::log_segment_survival(a+delta,b+delta,v,out.work);
    out.value=-std::exp(std::log(g)+log_s);
    return out;
  }
  double prev=a,log_weight=0;
  for (std::uint64_t j=1;j<=c.steps;++j) {
    ++out.work.bridge_steps;
    const std::uint64_t remaining=c.steps-j+1;
    double x=b;
    if (j<c.steps) {
      x=prev+(b-prev)/remaining+
        std::sqrt(vd*(static_cast<double>(remaining-1)/remaining))*
        detail::normal(seed,path,static_cast<std::uint32_t>(j),detail::bridge,out.work);
    }
    if (!std::isfinite(x) || !std::isfinite(x+delta))
      throw std::overflow_error("nonfinite shifted bridge node");
    if (x<=-delta) return out; // Both discrete target and continuous control KO.
    log_weight+=shifted_detail::log_segment_survival(prev+delta,x+delta,vd,out.work);
    if (x<=0) {
      // Target is knocked out. Conditional on this endpoint and the known
      // terminal value, the entire unsimulated control suffix has one factor.
      const double future_variance=vd*static_cast<double>(c.steps-j);
      log_weight+=shifted_detail::log_segment_survival(x+delta,b+delta,future_variance,out.work);
      out.value=-std::exp(std::log(g)+log_weight);
      return out;
    }
    prev=x;
  }
  out.value=g*(-std::expm1(log_weight));
  return out;
}
inline Sample sample_shifted(const Contract& c,std::uint64_t seed,std::uint64_t path) {
  return sample_shifted(c,.5826,seed,path);
}
} // namespace barrier_research

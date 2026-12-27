#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numbers>
#include <span>
#include <stdexcept>

namespace barrier_research {
struct Contract {
  double spot=100, strike=100, barrier=95, rate=.05, dividend=0, volatility=.2, maturity=1;
  unsigned steps=256;
};
struct Work { std::uint64_t normals=0, uniforms=0, bridge_steps=0, crossing_evals=0; };
enum class Method { forward, bridge_plain, bridge_cv, reflected_coin, reflected_weight };
struct Sample { double value=0; Work work{}; };

// Random123 Philox4x32-10: multiplication constants M0/M1 and Weyl keys W0/W1.
inline std::array<std::uint32_t,4> philox4x32(std::array<std::uint32_t,4> c,
                                            std::array<std::uint32_t,2> k) {
  for (unsigned r=0; r<10; ++r) {
    const std::uint64_t p0=std::uint64_t{0xD2511F53u}*c[0];
    const std::uint64_t p1=std::uint64_t{0xCD9E8D57u}*c[2];
    c={static_cast<std::uint32_t>(p1>>32)^c[1]^k[0], static_cast<std::uint32_t>(p1),
       static_cast<std::uint32_t>(p0>>32)^c[3]^k[1], static_cast<std::uint32_t>(p0)};
    k[0]+=0x9E3779B9u; k[1]+=0xBB67AE85u;
  }
  return c;
}
namespace detail {
inline void validate(const Contract& c) {
  for (double x : {c.spot,c.strike,c.barrier,c.rate,c.dividend,c.volatility,c.maturity})
    if (!std::isfinite(x)) throw std::invalid_argument("nonfinite contract input");
  if (!(c.spot>0 && c.strike>0 && c.barrier>0) || c.volatility<0 || c.maturity<0 || c.steps==0)
    throw std::invalid_argument("invalid contract domain");
}
// Counter = path low/high, node index, purpose. Key = seed low/high.
// Purpose tags are distinct, fixed identities, independent of early exits.
enum Purpose : std::uint32_t { terminal=1, bridge=2, forward=3, coin=4 };
inline std::array<std::uint32_t,4> bits(std::uint64_t seed,std::uint64_t path,
                                      std::uint32_t node,Purpose purpose) {
  return philox4x32({static_cast<std::uint32_t>(path),static_cast<std::uint32_t>(path>>32),
                    node,static_cast<std::uint32_t>(purpose)},
                   {static_cast<std::uint32_t>(seed),static_cast<std::uint32_t>(seed>>32)});
}
inline double uniform(std::uint32_t hi,std::uint32_t lo) {
  const std::uint64_t x=(std::uint64_t{hi}<<32)|lo;
  return (static_cast<double>(x>>12)+.5)*0x1p-52;
}
inline double normal(std::uint64_t seed,std::uint64_t path,std::uint32_t node,
                     Purpose purpose,Work& w) {
  const auto b=bits(seed,path,node,purpose);
  w.uniforms+=2; ++w.normals;
  return std::sqrt(-2*std::log(uniform(b[0],b[1]))) *
         std::cos(2*std::numbers::pi*uniform(b[2],b[3]));
}
inline double coin_uniform(std::uint64_t seed,std::uint64_t path,std::uint32_t node,Work& w) {
  const auto b=bits(seed,path,node,coin); ++w.uniforms;
  return uniform(b[0],b[1]);
}
inline double log_survival(double z) {
  return z<std::numbers::ln2 ? std::log(-std::expm1(-z)) : std::log1p(-std::exp(-z));
}
inline double deterministic(const Contract& c) {
  if (c.spot<=c.barrier) return 0;
  const double end=c.spot*std::exp((c.rate-c.dividend)*c.maturity);
  if (end<=c.barrier) return 0;
  return std::exp(-c.rate*c.maturity)*std::max(end-c.strike,0.0);
}
inline long double log_phi(long double x) {
  if (x>-20) return std::log(.5L*std::erfc(-x/std::sqrt(2.L)));
  // Mills-ratio asymptotic expansion, decreasing terms at x <= -20.
  const long double inv=1/(x*x);
  long double sum=1,term=1;
  for (int k=1;k<=24;++k) { term*=-(2*k-1)*inv; sum+=term; }
  return -.5L*x*x-std::log(-x)-.5L*std::log(2*std::numbers::pi_v<long double>)+std::log(sum);
}
inline long double log_diff_exp(long double x,long double y) {
  if (y>=x) return -std::numeric_limits<long double>::infinity();
  return x+std::log(-std::expm1(y-x));
}
} // namespace detail

inline double continuous_call(const Contract& c) {
  detail::validate(c);
  if (c.spot<=c.barrier) return 0;
  if (c.maturity==0 || c.volatility==0) return detail::deterministic(c);
  const long double a=std::log(static_cast<long double>(c.spot)/c.barrier);
  const long double sig2=static_cast<long double>(c.volatility)*c.volatility;
  const long double v=sig2*c.maturity, sd=std::sqrt(v);
  const long double mu=c.rate-c.dividend-.5L*sig2;
  const long double lower=std::max(0.L,std::log(static_cast<long double>(c.strike)/c.barrier));
  const auto log_j=[&](long double m) {
    const long double p=std::log(static_cast<long double>(c.barrier))+m+v/2+
                        detail::log_phi((m+v-lower)/sd);
    const long double q=std::log(static_cast<long double>(c.strike))+
                        detail::log_phi((m-lower)/sd);
    return detail::log_diff_exp(p,q);
  };
  const long double first=log_j(a+mu*c.maturity)-c.rate*c.maturity;
  const long double second=log_j(-a+mu*c.maturity)-2*mu*a/sig2-c.rate*c.maturity;
  return static_cast<double>(std::exp(detail::log_diff_exp(first,second)));
}

// Values include the initial and terminal observations. Log products preserve tiny
// prefixes until the final conversion; no heuristic small-weight exit is used.
inline double reflected_weight(std::span<const double> values,double variance_per_interval) {
  if (values.size()<2 || !(variance_per_interval>0) || !std::isfinite(variance_per_interval))
    throw std::invalid_argument("invalid reflected skeleton");
  bool negative=false; double log_weight=0;
  for (std::size_t j=0;j<values.size();++j) {
    const double x=values[j];
    if (!std::isfinite(x)) throw std::invalid_argument("nonfinite skeleton");
    if (x==0 || (negative && x>=0)) return 0;
    if (x<0) negative=true;
    else if (j>0) log_weight+=detail::log_survival(2*values[j-1]*x/variance_per_interval);
  }
  return std::exp(log_weight);
}

inline Sample sample(const Contract& c,Method method,std::uint64_t seed,std::uint64_t path) {
  detail::validate(c); Sample out;
  if (method!=Method::forward && method!=Method::bridge_plain && method!=Method::bridge_cv &&
      method!=Method::reflected_coin && method!=Method::reflected_weight)
    throw std::invalid_argument("invalid method");
  const bool correction=method!=Method::forward && method!=Method::bridge_plain;
  if (c.spot<=c.barrier) return out;
  if (c.maturity==0 || c.volatility==0) {
    out.value=correction ? 0 : detail::deterministic(c); return out;
  }
  const double a=std::log(c.spot/c.barrier), v=c.volatility*c.volatility*c.maturity;
  const double vd=v/c.steps, mu=c.rate-c.dividend-.5*c.volatility*c.volatility;
  const auto payoff=[&](double x) {
    return std::exp(-c.rate*c.maturity)*std::max(c.barrier*std::exp(x)-c.strike,0.0);
  };
  if (method==Method::forward) {
    double x=a;
    for (unsigned j=0;j<c.steps;++j) {
      x+=mu*(c.maturity/c.steps)+std::sqrt(vd)*detail::normal(seed,path,j,detail::forward,out.work);
      if (x<=0) return out;
    }
    out.value=payoff(x); return out;
  }
  const double b=a+mu*c.maturity+std::sqrt(v)*detail::normal(seed,path,0,detail::terminal,out.work);
  if (b<=0) return out;
  const double g=payoff(b); if (g==0) return out;
  const bool reflected=method==Method::reflected_coin || method==Method::reflected_weight;
  const double endpoint=reflected ? -b : b;
  double prev=a,log_weight=0; bool hit=false;
  for (std::uint64_t j=1;j<=c.steps;++j) {
    ++out.work.bridge_steps;
    const std::uint64_t remaining=c.steps-j+1;
    double x=endpoint;
    if (j<c.steps) {
      x=prev+(endpoint-prev)/remaining+
        std::sqrt(vd*(static_cast<double>(remaining-1)/remaining))*
        detail::normal(seed,path,static_cast<std::uint32_t>(j),detail::bridge,out.work);
    }
    if (!reflected) {
      if (x<=0) return out;
      if (method==Method::bridge_cv) {
        ++out.work.crossing_evals;
        log_weight+=detail::log_survival(2*prev*x/vd);
      }
    } else if (method==Method::reflected_coin) {
      if (!hit) {
        if (x<=0) hit=true;
        else {
          ++out.work.crossing_evals;
          hit=detail::coin_uniform(seed,path,static_cast<std::uint32_t>(j),out.work)<std::exp(-2*prev*x/vd);
        }
      }
      if ((hit ? -x : x)<=0) return out;
    } else {
      if (x==0 || (hit && x>=0)) return out;
      if (x<0) hit=true;
      else {
        ++out.work.crossing_evals;
        log_weight+=detail::log_survival(2*prev*x/vd);
      }
    }
    prev=x;
  }
  if (reflected) {
    ++out.work.crossing_evals; // terminal conditional crossing probability q
    out.value=g*std::exp(-2*a*b/v+(method==Method::reflected_weight ? log_weight : 0));
  } else out.value=method==Method::bridge_cv ? g*(-std::expm1(log_weight)) : g;
  return out;
}
} // namespace barrier_research

#pragma once
#include "core.hpp"
#include <vector>

namespace barrier_research {
namespace coarse_detail {
inline std::vector<unsigned> grid(unsigned steps,unsigned count) {
  if (count==0 || count>steps) throw std::invalid_argument("coarse_intervals must be in [1,steps]");
  std::vector<unsigned> nodes(static_cast<std::size_t>(count)+1);
  for (std::uint64_t k=0;k<=count;++k)
    nodes[k]=static_cast<unsigned>(k*steps/count);
  return nodes;
}
inline double logsumexp(std::span<const double> x) {
  const double maximum=*std::max_element(x.begin(),x.end());
  if (maximum==-std::numeric_limits<double>::infinity()) return maximum;
  double sum=0; for (double value:x) sum+=std::exp(value-maximum);
  return maximum+std::log(sum);
}
struct LastHit {
  std::vector<double> log_weights;
  double log_q;
};
// z_i=2*x_i*x_(i+1)/(sigma^2*dt_i). Return log(q_i product_{j>i}s_j).
// Keeping log q_i directly preserves probabilities smaller than exp's range.
inline LastHit last_hit(std::span<const double> z) {
  if (z.empty()) throw std::invalid_argument("empty interval list");
  LastHit result; result.log_weights.resize(z.size());
  double suffix=0;
  for (std::size_t i=z.size();i-->0;) {
    if (!(z[i]>0) || std::isnan(z[i])) throw std::invalid_argument("nonpositive crossing exponent");
    result.log_weights[i]=-z[i]+suffix;
    suffix+=detail::log_survival(z[i]);
  }
  // The algebraic identity sum weights = 1-product s supplies stable Q even
  // when every individual survival rounds to one or q_i underflows.
  result.log_q=logsumexp(result.log_weights);
  return result;
}
inline unsigned select(const LastHit& distribution,double u) {
  if (!(u>0 && u<1)) throw std::invalid_argument("selector uniform outside (0,1)");
  double cumulative=0;
  for (std::size_t i=0;i<distribution.log_weights.size();++i) {
    cumulative+=std::exp(distribution.log_weights[i]-distribution.log_q);
    if (u<cumulative) return static_cast<unsigned>(i);
  }
  // At most a rounding remainder in the normalized cumulative distribution.
  return static_cast<unsigned>(distribution.log_weights.size()-1);
}
} // namespace coarse_detail

inline Sample sample_coarse(const Contract& c,unsigned coarse_intervals,
                            std::uint64_t seed,std::uint64_t path) {
  detail::validate(c);
  if (coarse_intervals==0 || coarse_intervals>c.steps)
    throw std::invalid_argument("coarse_intervals must be in [1,steps]");
  // These endpoint identities include counters, early exits and FP operations.
  if (coarse_intervals==1) return sample(c,Method::reflected_weight,seed,path);
  if (coarse_intervals==c.steps) return sample(c,Method::bridge_cv,seed,path);
  Sample out;
  if (c.spot<=c.barrier || c.volatility==0 || c.maturity==0) return out;
  const auto nodes=coarse_detail::grid(c.steps,coarse_intervals);
  const double a=std::log(c.spot/c.barrier),v=c.volatility*c.volatility*c.maturity;
  const double vd=v/c.steps,mu=c.rate-c.dividend-.5*c.volatility*c.volatility;
  const double b=a+mu*c.maturity+std::sqrt(v)*detail::normal(seed,path,0,detail::terminal,out.work);
  if (b<=0) return out;
  const double g=std::exp(-c.rate*c.maturity)*std::max(c.barrier*std::exp(b)-c.strike,0.0);
  if (g==0) return out;
  std::vector<double> values(static_cast<std::size_t>(coarse_intervals)+1);
  values[0]=a;
  for (unsigned k=1;k<=coarse_intervals;++k) {
    ++out.work.bridge_steps;
    double x=b;
    if (k<coarse_intervals) {
      const unsigned gap=nodes[k]-nodes[k-1],remaining=c.steps-nodes[k-1];
      x=values[k-1]+(b-values[k-1])*(static_cast<double>(gap)/remaining)+
        std::sqrt(vd*gap*(static_cast<double>(c.steps-nodes[k])/remaining))*
        detail::normal(seed,path,nodes[k],detail::bridge,out.work);
    }
    if (x<=0) return out;
    values[k]=x;
  }
  std::vector<double> exponents(coarse_intervals);
  for (unsigned i=0;i<coarse_intervals;++i) {
    ++out.work.crossing_evals;
    exponents[i]=2*values[i]*values[i+1]/(vd*(nodes[i+1]-nodes[i]));
  }
  const auto distribution=coarse_detail::last_hit(exponents);
  if (distribution.log_q==-std::numeric_limits<double>::infinity()) return out;
  // Purpose 5 is independent of terminal, bridge, forward and crossing coins.
  const auto random=detail::bits(seed,path,0,static_cast<detail::Purpose>(5));
  ++out.work.uniforms;
  const unsigned selected=coarse_detail::select(distribution,detail::uniform(random[0],random[1]));
  double log_weight=0;
  for (unsigned interval=0;interval<=selected;++interval) {
    const bool reflected=interval==selected;
    double prev=values[interval];
    const double endpoint=reflected ? -values[interval+1] : values[interval+1];
    bool negative=false;
    // Coarse endpoints are already observed. Only interior fine observations
    // need drawing or testing; the selected endpoint is guaranteed negative.
    for (std::uint64_t node=std::uint64_t{nodes[interval]}+1;node<nodes[interval+1];++node) {
      ++out.work.bridge_steps;
      const unsigned remaining=nodes[interval+1]-static_cast<unsigned>(node)+1;
      const double x=prev+(endpoint-prev)/remaining+
        std::sqrt(vd*(static_cast<double>(remaining-1)/remaining))*
        detail::normal(seed,path,static_cast<std::uint32_t>(node),detail::bridge,out.work);
      if (!reflected) {
        if (x<=0) return out;
      } else {
        if (x==0 || (negative && x>=0)) return out;
        if (x<0) negative=true;
        else {
          ++out.work.crossing_evals;
          log_weight+=detail::log_survival(2*prev*x/vd);
        }
      }
      prev=x;
    }
  }
  // No q_selected: its probability is already incorporated into Q and selection.
  out.value=std::exp(std::log(g)+distribution.log_q+log_weight);
  return out;
}
} // namespace barrier_research

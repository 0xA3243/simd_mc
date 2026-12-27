#include "shifted.hpp"
#include <bit>
#include <iostream>
#include <string>

using namespace barrier_research;
namespace {
unsigned checks=0;
void require(bool ok,const std::string& label) {
  ++checks; if (!ok) throw std::runtime_error(label);
}
void near(double x,double y,double tol,const std::string& label) {
  require(std::isfinite(x) && std::isfinite(y) && std::abs(x-y)<=tol,
          label+" got="+std::to_string(x)+" expected="+std::to_string(y));
}
bool same_work(const Work& a,const Work& b) {
  return a.normals==b.normals && a.uniforms==b.uniforms &&
    a.bridge_steps==b.bridge_steps && a.crossing_evals==b.crossing_evals;
}
void zero_shift() {
  // A zero-shift control must preserve the existing estimator and actual work.
  for (double strike : {85.,100.,110.}) for (unsigned steps : {1u,7u,64u}) {
    Contract c; c.strike=strike; c.steps=steps;
    for (std::uint64_t p=0;p<2000;++p) {
      const auto x=sample_shifted(c,0,37,p),y=sample(c,Method::bridge_cv,37,p);
      require(std::bit_cast<std::uint64_t>(x.value)==std::bit_cast<std::uint64_t>(y.value),
              "zero shift value must equal ordinary CV bitwise");
      require(same_work(x.work,y.work),"zero shift actual work must equal ordinary CV");
    }
  }
}
void one_date_oracle() {
  // In a maturity-only contract the discrete payoff is known after the endpoint;
  // the remaining continuous bridge can be integrated exactly, with signed output.
  for (double strike : {70.,105.}) {
    Contract c; c.strike=strike; c.steps=1;
    const double shift=1.,hc=c.barrier*std::exp(-shift*c.volatility*std::sqrt(c.maturity));
    const double a=std::log(c.spot/c.barrier),delta=std::log(c.barrier/hc);
    const double variance=c.volatility*c.volatility*c.maturity;
    bool negative_seen=false,positive_seen=false;
    for (std::uint64_t p=0;p<4000;++p) {
      Work w;
      const double b=a+(c.rate-c.dividend-.5*c.volatility*c.volatility)*c.maturity+
        std::sqrt(variance)*detail::normal(91,p,0,detail::terminal,w);
      const double g=std::exp(-c.rate*c.maturity)*std::max(c.barrier*std::exp(b)-c.strike,0.0);
      const double control=b<=-delta ? 0 : g*(-std::expm1(-2*(a+delta)*(b+delta)/variance));
      const double expected=(b>0 ? g : 0)-control;
      const auto x=sample_shifted(c,shift,91,p);
      near(x.value,expected,5e-13,"one-date shifted conditional oracle");
      require(x.work.normals==1 && x.work.uniforms==2,"one-date endpoint-only work");
      negative_seen|=x.value<0; positive_seen|=x.value>0;
      if (b<=0) require(x.work.bridge_steps==0,"terminal target knockout integrates without bridge work");
    }
    require(positive_seen,"one-date positive correction observed");
    require(strike< hc ? negative_seen : !negative_seen,"terminal between barriers supports signed residual");
  }
}
void first_hit_suffix_oracle() {
  Contract c; c.steps=16; c.strike=75;
  const double shift=1.,delta=shift*c.volatility*std::sqrt(c.maturity/c.steps);
  const double a=std::log(c.spot/c.barrier),v=c.volatility*c.volatility*c.maturity,vd=v/c.steps;
  bool found=false;
  for (std::uint64_t p=0;p<10000 && !found;++p) {
    Work w;
    const double b=a+(c.rate-c.dividend-.5*c.volatility*c.volatility)*c.maturity+
      std::sqrt(v)*detail::normal(77,p,0,detail::terminal,w);
    const double x=a+(b-a)/c.steps+std::sqrt(vd*(double(c.steps-1)/c.steps))*
      detail::normal(77,p,1,detail::bridge,w);
    if (b>0 && x<0 && x>-delta) {
      const double prefix=-std::expm1(-2*(a+delta)*(x+delta)/vd);
      const double suffix=-std::expm1(-2*(x+delta)*(b+delta)/(vd*(c.steps-1)));
      const double payoff=std::exp(-c.rate*c.maturity)*(c.barrier*std::exp(b)-c.strike);
      const auto s=sample_shifted(c,shift,77,p);
      near(s.value,-payoff*prefix*suffix,2e-12,"first target hit integrates complete conditional suffix");
      require(s.work.normals==2 && s.work.bridge_steps==1 && s.work.crossing_evals==2,
              "first target hit draws no unsampled future nodes");
      found=true;
    }
  }
  require(found,"first-hit conditional-suffix fixture exists");
}

// Independent full-grid reference: simulate all monitored values even after the
// target fails and multiply ordinary (not log) lower-barrier survival factors.
// It never invokes shifted.hpp or the stopped estimator's survival helper.
double full_grid_control(const Contract& c,double shift,std::uint64_t seed,std::uint64_t path) {
  const double hc=c.barrier*std::exp(-shift*c.volatility*std::sqrt(c.maturity/c.steps));
  const double a=std::log(c.spot/c.barrier),delta=std::log(c.barrier/hc);
  const double v=c.volatility*c.volatility*c.maturity,vd=v/c.steps;
  Work w;
  const double b=a+(c.rate-c.dividend-.5*c.volatility*c.volatility)*c.maturity+
    std::sqrt(v)*detail::normal(seed,path,0,detail::terminal,w);
  double previous=a,probability=1;
  bool alive=true;
  for (unsigned j=1;j<=c.steps;++j) {
    const unsigned left=c.steps-j+1;
    const double next=j==c.steps ? b : previous+(b-previous)/left+
      std::sqrt(vd*double(left-1)/left)*detail::normal(seed,path,j,detail::bridge,w);
    alive=alive && next>0;
    if (previous+delta<=0 || next+delta<=0) probability=0;
    else probability*=-std::expm1(-2*(previous+delta)*(next+delta)/vd);
    previous=next;
  }
  const double g=std::exp(-c.rate*c.maturity)*std::max(c.barrier*std::exp(b)-c.strike,0.0);
  return g*((alive ? 1. : 0.)-probability);
}
struct Moments {
  std::uint64_t n=0; double mean=0,m2=0;
  void add(double x) { ++n; const double d=x-mean; mean+=d/static_cast<double>(n); m2+=d*(x-mean); }
  double se() const { return std::sqrt(m2/static_cast<double>(n-1)/static_cast<double>(n)); }
};
void statistical_tests() {
  // Fixed before execution: six paired comparisons, 40000 paths per comparison,
  // six standard errors plus 1e-9; no seed/scenario selection after observing data.
  constexpr std::uint64_t paths=40000;
  for (unsigned scenario=0;scenario<3;++scenario) for (double shift : {.5826,1.}) {
    Contract c; c.steps=std::array{4u,16u,64u}[scenario];
    c.strike=std::array{70.,100.,85.}[scenario];
    c.barrier=std::array{95.,80.,99.}[scenario];
    if (scenario==2) { c.volatility=.4; c.rate=-.03; c.dividend=.07; }
    Contract control=c;
    control.barrier=c.barrier*std::exp(-shift*c.volatility*std::sqrt(c.maturity/c.steps));
    const double baseline=continuous_call(control);
    const std::uint64_t seed=0xb7369ac1ULL+scenario;
    Moments stopped_full,stopped_plain,stopped_forward;
    for (std::uint64_t p=0;p<paths;++p) {
      const auto stopped=sample_shifted(c,shift,seed,p);
      const double full=full_grid_control(c,shift,seed,p);
      const double plain=sample(c,Method::bridge_plain,seed,p).value;
      const double forward=sample(c,Method::forward,seed,p).value;
      require(std::isfinite(stopped.value),"finite signed shifted residual");
      stopped_full.add(stopped.value-full);
      stopped_plain.add(stopped.value+baseline-plain);
      stopped_forward.add(stopped.value+baseline-forward);
    }
    for (const Moments& m : {stopped_full,stopped_plain,stopped_forward})
      require(std::abs(m.mean)<=6*m.se()+1e-9,"paired six-SE shifted expectation/price agreement");
    std::cout<<"scenario="<<scenario<<" shift="<<shift
      <<" stopped_minus_full="<<stopped_full.mean<<" se="<<stopped_full.se()
      <<" total_minus_bridge_plain="<<stopped_plain.mean<<" se="<<stopped_plain.se()
      <<" total_minus_forward="<<stopped_forward.mean<<" se="<<stopped_forward.se()<<'\n';
  }
}
template<class F> void rejects(F f,const std::string& label) {
  bool rejected=false; try { f(); } catch (const std::invalid_argument&) { rejected=true; }
  require(rejected,label);
}
void boundaries() {
  Contract c; c.steps=16; c.strike=70;
  for (double spot : {95.,93.,70.}) {
    c.spot=spot;
    Contract lower=c; lower.barrier=c.barrier*std::exp(-.5826*c.volatility*std::sqrt(c.maturity/c.steps));
    const auto s=sample_shifted(c,.5826,1,0);
    near(s.value,-continuous_call(lower),0,"initial target knockout subtracts shifted analytical control");
    require(same_work(s.work,Work{}),"initial knockout does no random work");
  }
  for (unsigned scenario=0;scenario<4;++scenario) {
    c=Contract{}; c.strike=70;
    if (scenario<2) c.volatility=0; else c.maturity=0;
    if (scenario==1) c.rate=-.5;
    if (scenario==3) c.barrier=c.spot;
    const auto s=sample_shifted(c,.5826,4,8);
    near(s.value,0,0,"zero-time/zero-volatility exact deterministic residual");
    require(same_work(s.work,Work{}),"deterministic branch does no random work");
  }
  c=Contract{};
  for (double shift : {-1.,std::numeric_limits<double>::infinity(),std::numeric_limits<double>::quiet_NaN()})
    rejects([&]{(void)sample_shifted(c,shift,1,0);},"invalid shift rejected");
  rejects([&]{(void)sample_shifted(c,1e10,1,0);},"unrepresentable shifted barrier rejected");
  for (unsigned field=0;field<5;++field) {
    Contract bad;
    if (field==0) bad.steps=0;
    if (field==1) bad.barrier=0;
    if (field==2) bad.maturity=-1;
    if (field==3) bad.rate=std::numeric_limits<double>::infinity();
    if (field==4) bad.volatility=std::numeric_limits<double>::quiet_NaN();
    rejects([&]{(void)sample_shifted(bad,.5826,1,0);},"invalid contract rejected");
  }
  const auto x=sample_shifted(c,3,7),y=sample_shifted(c,.5826,3,7);
  require(x.value==y.value && same_work(x.work,y.work),"default factor is .5826");
}
} // namespace
int main() try {
  zero_shift(); one_date_oracle(); first_hit_suffix_oracle(); boundaries(); statistical_tests();
  std::cout<<"PASS "<<checks<<" shifted checks\n";
  return 0;
} catch (const std::exception& e) { std::cerr<<"FAIL "<<e.what()<<'\n'; return 1; }

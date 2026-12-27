#include "core.hpp"
#include <functional>
#include <iostream>
#include <string>
#include <vector>

using namespace barrier_research;
namespace {
unsigned checks=0;
void require(bool condition,const std::string& label) {
  ++checks; if (!condition) throw std::runtime_error(label);
}
void near(double x,double y,double atol,double rtol,const std::string& label) {
  require(std::isfinite(x) && std::isfinite(y) && std::abs(x-y)<=atol+rtol*std::abs(y),
          label+" got="+std::to_string(x)+" expected="+std::to_string(y));
}
template<class F> void rejects(F f,const std::string& label) {
  bool rejected=false; try { f(); } catch (const std::invalid_argument&) { rejected=true; }
  require(rejected,label);
}
// Adaptive Simpson, independently integrating the density rather than sampling.
double integrate(const std::function<double(double)>& f,double a,double b,double tol=1e-11) {
  if (a>=b) return 0;
  const auto recurse=[&](auto&& self,double l,double r,double fl,double fm,double fr,
                         double whole,double eps,int depth)->double {
    const double m=(l+r)/2,lm=(l+m)/2,rm=(m+r)/2;
    const double f1=f(lm),f2=f(rm);
    const double left=(m-l)*(fl+4*f1+fm)/6,right=(r-m)*(fm+4*f2+fr)/6;
    const double delta=left+right-whole;
    if (depth==0 || std::abs(delta)<=15*eps) return left+right+delta/15;
    return self(self,l,m,fl,f1,fm,left,eps/2,depth-1)+
           self(self,m,r,fm,f2,fr,right,eps/2,depth-1);
  };
  const double m=(a+b)/2,fa=f(a),fm=f(m),fb=f(b);
  return recurse(recurse,a,b,fa,fm,fb,(b-a)*(fa+4*fm+fb)/6,tol,24);
}
double density(double z) { return std::exp(-z*z/2)/std::sqrt(2*std::numbers::pi); }
double density_price(const Contract& c) {
  const double a=std::log(c.spot/c.barrier),v=c.volatility*c.volatility*c.maturity;
  const double sd=std::sqrt(v),m=a+(c.rate-c.dividend-.5*c.volatility*c.volatility)*c.maturity;
  const double lower=std::max(0.0,std::log(c.strike/c.barrier));
  return integrate([&](double z) {
    const double y=m+sd*z;
    return density(z)*(-std::expm1(-2*a*y/v))*std::exp(-c.rate*c.maturity)*
           std::max(c.barrier*std::exp(y)-c.strike,0.0);
  },std::max(-14.0,(lower-m)/sd),14,1e-10);
}
void random_tests() {
  require(philox4x32({0,0,0,0},{0,0})==
          std::array<std::uint32_t,4>{0x6627e8d5u,0xe169c58du,0xbc57ac4cu,0x9b00dbd8u},"Random123 KAT");
  require(philox4x32({0xffffffffu,0xffffffffu,0xffffffffu,0xffffffffu},{0xffffffffu,0xffffffffu})==
          std::array<std::uint32_t,4>{0x408f276du,0x41c83b0eu,0xa20bc7c6u,0x6d5451fdu},"Random123 all-ones KAT");
  require(philox4x32({0x243f6a88u,0x85a308d3u,0x13198a2eu,0x03707344u},{0xa4093822u,0x299f31d0u})==
          std::array<std::uint32_t,4>{0xd16cfe09u,0x94fdccebu,0x5001e420u,0x24126ea1u},"Random123 pi KAT");
  require(detail::uniform(0,0)>0 && detail::uniform(0xffffffffu,0xffffffffu)<1,"uniform boundaries");
  for (std::uint64_t p=0;p<1000;++p) {
    const auto bits=detail::bits(17,p,3,detail::bridge);
    require(bits==detail::bits(17,p,3,detail::bridge),"counter reproducibility");
    require(bits!=detail::bits(17,p+(std::uint64_t{1}<<32),3,detail::bridge),"path high separation");
    require(bits!=detail::bits(18,p,3,detail::bridge),"seed separation");
    require(bits!=detail::bits(17,p,4,detail::bridge),"node separation");
    require(bits!=detail::bits(17,p,3,detail::coin),"purpose separation");
    const double u=detail::uniform(bits[0],bits[1]); require(u>0 && u<1,"open uniform");
  }
}
void fixtures_and_quadrature() {
  const std::array x1={1.,-.5,-1.},x2={1.,.5,-1.},xz={1.,0.,-1.};
  const std::array x3={1.,-.5,.2,-1.};
  near(reflected_weight(x1,.4),1,0,0,"first interval sign change");
  near(reflected_weight(x2,.4),-std::expm1(-1/.4),1e-15,0,"positive prefix");
  near(reflected_weight(x3,.4),0,0,0,"return positive");
  near(reflected_weight(xz,.4),0,0,0,"exact zero");
  for (const auto& [a,b] : std::array<std::pair<double,double>,7>{{{.01,.03},{.2,.4},{1.,1.},{3.,3.},{8.,8.},{8.,.01},{.01,8.}}}) {
    const double sd=.5,mean=(a-b)/2,cut=-mean/sd;
    const auto f=[&](double z) {
      const std::array skeleton={a,std::max(0.0,mean+sd*z),-b};
      return density(z)*reflected_weight(skeleton,.5);
    };
    // Integrate the negative half analytically: W jumps from 1 to 0 at zero.
    // Adaptive quadrature must not treat the equality convention as a point mass.
    const double split=std::clamp(cut,-14.,14.);
    const double ew=.5*std::erfc(-cut/std::sqrt(2.))+integrate(f,split,14,1e-12);
    const long double q=std::exp(-2.L*a*b);
    const long double tail=.5L*std::erfc((static_cast<long double>(a)+b)/std::sqrt(2.L));
    const double expected=static_cast<double>(q-tail);
    near(static_cast<double>(q)*ew,expected,1e-70,2e-9,"two-monitor conditional oracle");
    const auto f2=[&](double z) {
      const std::array skeleton={a,std::max(0.0,mean+sd*z),-b};
      const double weight=reflected_weight(skeleton,.5);
      return density(z)*weight*weight;
    };
    const double ew2=.5*std::erfc(-cut/std::sqrt(2.))+integrate(f2,split,14,1e-12);
    const auto erfcx=[](long double z) { return std::exp(z*z)*std::erfc(z); };
    const long double scale=.5L*std::exp(-2.L*mean*mean);
    const long double j1=scale*erfcx((static_cast<long double>(a)+b)/std::sqrt(2.L));
    const long double j2=scale*erfcx((3.L*a+b)/std::sqrt(2.L));
    near(ew2,static_cast<double>(1-2*j1+j2),2e-11,2e-10,"two-monitor second-moment oracle");
  }
  for (double h : {70.,95.,100.,105.}) for (const auto& [r,d] :
       std::array<std::pair<double,double>,3>{{{.05,0},{-.04,.08},{.12,.03}}}) {
    Contract c; c.spot=110; c.barrier=h; c.strike=100; c.rate=r; c.dividend=d;
    near(continuous_call(c),density_price(c),3e-9,2e-10,"independent killed-density quadrature");
  }
  Contract c; c.steps=1;
  for (std::uint64_t p=0;p<1000;++p) {
    Work w;
    const double a=std::log(c.spot/c.barrier),v=c.volatility*c.volatility*c.maturity;
    const double b=a+(c.rate-c.dividend-.5*c.volatility*c.volatility)*c.maturity+
                   std::sqrt(v)*detail::normal(1,p,0,detail::terminal,w);
    const double expected=b<=0 ? 0 : std::exp(-c.rate*c.maturity)*
      std::max(c.barrier*std::exp(b)-c.strike,0.0)*std::exp(-2*a*b/v);
    for (auto method : {Method::bridge_cv,Method::reflected_coin,Method::reflected_weight}) {
      const auto s=sample(c,method,1,p);
      near(s.value,expected,1e-13,2e-14,"one-monitor exact correction");
      require(s.work.normals==1 && s.work.uniforms==2,"one monitor has no inner normal/coin");
    }
  }
}
void boundary_tests() {
  constexpr std::array methods={Method::forward,Method::bridge_plain,Method::bridge_cv,Method::reflected_coin,Method::reflected_weight};
  Contract c; c.barrier=c.spot;
  near(continuous_call(c),0,0,0,"initial touch price");
  for (auto m:methods) {
    const auto s=sample(c,m,7,1); near(s.value,0,0,0,"initial touch sample");
    require(s.work.normals==0 && s.work.uniforms==0,"initial touch no random work");
  }
  c=Contract{}; c.volatility=0;
  const double expected=100-100*std::exp(-.05);
  near(continuous_call(c),expected,1e-13,0,"deterministic price");
  for (std::size_t j=0;j<methods.size();++j)
    near(sample(c,methods[j],1,2).value,j<2 ? expected : 0,1e-13,0,"zero vol sample");
  c.rate=-.2; near(continuous_call(c),0,0,0,"deterministic terminal knockout");
  c=Contract{}; c.maturity=0; c.strike=90;
  near(continuous_call(c),10,0,0,"expiry intrinsic");
  for (std::size_t j=0;j<methods.size();++j)
    near(sample(c,methods[j],1,2).value,j<2 ? 10 : 0,0,0,"zero maturity sample");
  require(detail::log_survival(100)<0,"tiny crossing retained in log survival");
  for (unsigned field=0;field<10;++field) {
    Contract bad;
    if (field==0) bad.spot=0;
    if (field==1) bad.strike=-1;
    if (field==2) bad.barrier=0;
    if (field==3) bad.volatility=-.1;
    if (field==4) bad.maturity=-1;
    if (field==5) bad.steps=0;
    if (field==6) bad.rate=std::numeric_limits<double>::infinity();
    if (field==7) bad.dividend=std::numeric_limits<double>::quiet_NaN();
    if (field==8) bad.volatility=std::numeric_limits<double>::infinity();
    if (field==9) bad.spot=std::numeric_limits<double>::quiet_NaN();
    rejects([&]{(void)continuous_call(bad);},"invalid continuous contract");
    for (auto m:methods) rejects([&]{(void)sample(bad,m,1,0);},"invalid sample contract");
  }
}
struct Moments {
  std::uint64_t n=0; double mean=0,m2=0;
  void add(double x) { ++n; const double d=x-mean; mean+=d/n; m2+=d*(x-mean); }
  double se() const { return std::sqrt(m2/(n-1)/n); }
};
void statistical_tests() {
  // Preregistered before execution: 3 fixed contracts/seeds, 40000 paths each,
  // paired-difference tests at 6 standard errors (no seed or scenario selection).
  constexpr std::uint64_t n=40000;
  constexpr std::array methods={Method::forward,Method::bridge_plain,Method::bridge_cv,Method::reflected_coin,Method::reflected_weight};
  for (unsigned scenario=0;scenario<3;++scenario) {
    Contract c; c.barrier=std::array{80.,95.,99.}[scenario];
    c.steps=std::array{16u,32u,64u}[scenario]; c.volatility=scenario==2 ? .4 : .2;
    const double baseline=continuous_call(c);
    std::array<Moments,4> differences; Moments second_moment_difference;
    for (std::uint64_t p=0;p<n;++p) {
      std::array<double,5> x;
      for (std::size_t j=0;j<methods.size();++j) {
        const auto s=sample(c,methods[j],0x92d68ca2ULL+scenario,p);
        require(std::isfinite(s.value) && s.value>=0,"finite nonnegative sample");
        x[j]=s.value+(j>=2 ? baseline : 0);
      }
      for (std::size_t j=1;j<x.size();++j) differences[j-1].add(x[j]-x[0]);
      second_moment_difference.add((x[3]-baseline)*(x[3]-baseline)-(x[4]-baseline)*(x[4]-baseline));
    }
    for (const auto& d:differences)
      require(std::abs(d.mean)<=6*d.se()+1e-8,"six-SE estimator price agreement scenario "+std::to_string(scenario));
    // Direct paired correction means, a stronger coin-vs-weight expectation test.
    Moments coin_weight;
    for (std::uint64_t p=0;p<n;++p)
      coin_weight.add(sample(c,Method::reflected_coin,0x92d68ca2ULL+scenario,p).value-
                      sample(c,Method::reflected_weight,0x92d68ca2ULL+scenario,p).value);
    require(std::abs(coin_weight.mean)<=6*coin_weight.se()+1e-8,"coin/weighted expectation agreement");
    require(second_moment_difference.mean>=-6*second_moment_difference.se()-1e-8,"weighted second moment");
    std::cout<<"statistical scenario="<<scenario<<" coin_minus_weight="<<coin_weight.mean
             <<" se="<<coin_weight.se()<<" second_moment_difference="<<second_moment_difference.mean
             <<" se="<<second_moment_difference.se()<<'\n';
  }
}
} // namespace
int main() try {
  random_tests(); fixtures_and_quadrature(); boundary_tests(); statistical_tests();
  std::cout<<"PASS "<<checks<<" checks\n"; return 0;
} catch (const std::exception& e) { std::cerr<<"FAIL "<<e.what()<<'\n'; return 1; }

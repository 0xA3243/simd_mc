#include "coarse.hpp"
#include <bit>
#include <iostream>
#include <string>

using namespace barrier_research;
namespace {
std::uint64_t checks=0;
void require(bool truth,const std::string& label) { ++checks; if (!truth) throw std::runtime_error(label); }
void near(double x,double y,double absolute,double relative,const std::string& label) {
  require(std::isfinite(x) && std::isfinite(y) && std::abs(x-y)<=absolute+relative*std::abs(y),label);
}
bool same_work(Work a,Work b) {
  return a.normals==b.normals && a.uniforms==b.uniforms && a.bridge_steps==b.bridge_steps && a.crossing_evals==b.crossing_evals;
}
void endpoint_and_boundary_tests() {
  for (unsigned steps : {1u,2u,17u,64u}) for (double h : {80.,95.,99.}) {
    Contract c; c.steps=steps; c.barrier=h;
    for (std::uint64_t path=0;path<2000;++path) {
      const auto one=sample_coarse(c,1,901,path),full=sample_coarse(c,steps,901,path);
      const auto reflected=sample(c,Method::reflected_weight,901,path),cv=sample(c,Method::bridge_cv,901,path);
      // M=1 makes C=1 and C=M the same method mathematically, although the
      // frozen core has a harmless final rounding difference between formulas.
      require(std::bit_cast<std::uint64_t>(one.value)==std::bit_cast<std::uint64_t>(reflected.value),"C1 pathwise value");
      require(same_work(one.work,reflected.work),"C1 pathwise work");
      if (steps>1) {
        require(std::bit_cast<std::uint64_t>(full.value)==std::bit_cast<std::uint64_t>(cv.value),"full-grid pathwise value");
        require(same_work(full.work,cv.work),"full-grid pathwise work");
      } else near(full.value,cv.value,1e-13,2e-14,"M1 dual endpoint identity");
    }
  }
  for (unsigned count : {0u,65u}) {
    Contract c; c.steps=64; bool rejected=false;
    try { (void)sample_coarse(c,count,1,0); } catch (const std::invalid_argument&) { rejected=true; }
    require(rejected,"invalid coarse count");
  }
  for (unsigned steps : {17u,63u,64u}) for (unsigned count : {2u,4u,8u,16u}) {
    const auto nodes=coarse_detail::grid(steps,count);
    require(nodes.front()==0 && nodes.back()==steps,"grid endpoints");
    for (unsigned k=1;k<=count;++k) {
      require(nodes[k]>nodes[k-1],"strictly increasing nondivisor grid");
      require(nodes[k]==std::uint64_t{k}*steps/count,"floor grid");
    }
  }
  for (unsigned count : {1u,2u,4u,16u,64u}) {
    Contract c; c.steps=64; c.barrier=100;
    auto s=sample_coarse(c,count,1,0);
    require(s.value==0 && same_work(s.work,Work{}),"initial touch");
    c.barrier=95; c.volatility=0; s=sample_coarse(c,count,1,0);
    require(s.value==0 && same_work(s.work,Work{}),"zero volatility correction");
    c.volatility=.2; c.maturity=0; s=sample_coarse(c,count,1,0);
    require(s.value==0 && same_work(s.work,Work{}),"zero maturity correction");
  }
}
void numerical_tests() {
  for (const auto& exponents : std::vector<std::vector<double>>{
       {1e-18,2e-18,1e-16}, {.001,.3,4.,19.}, {40.,50.,60.},
       {700.,701.,702.}, {1000.,1001.,1002.}, {1e-12,1000.,1e-9}}) {
    const auto actual=coarse_detail::last_hit(exponents);
    long double log_survival=0;
    for (double z:exponents) log_survival+=std::log(-std::expm1(-static_cast<long double>(z)));
    // Independent extended-precision Q=1-product s. For tails z>~45,
    // long-double survival itself rounds to one; sum explicit last-hit masses.
    std::vector<long double> masses(exponents.size());
    long double suffix=1,total=0;
    for (std::size_t i=exponents.size();i-->0;) {
      masses[i]=std::exp(-static_cast<long double>(exponents[i]))*suffix;
      total+=masses[i]; suffix*=-std::expm1(-static_cast<long double>(exponents[i]));
    }
    near(actual.log_q,static_cast<double>(std::log(total)),2e-12,2e-14,"logQ stable tiny/large variance");
    if (exponents.front()<1) near(std::exp(actual.log_q),static_cast<double>(-std::expm1(log_survival)),2e-15,2e-14,"Q complement identity");
    double sum=0;
    for (std::size_t i=0;i<exponents.size();++i) {
      const double p=std::exp(actual.log_weights[i]-actual.log_q); sum+=p;
      near(p,static_cast<double>(masses[i]/total),2e-14,2e-12,"last-hit probabilities");
    }
    near(sum,1,2e-13,0,"selector normalization");
    for (double u : {.0001,.2,.5,.9,.9999}) {
      const auto chosen=coarse_detail::select(actual,u);
      long double cumulative=0; unsigned oracle=static_cast<unsigned>(exponents.size()-1);
      for (unsigned i=0;i<exponents.size();++i) {
        cumulative+=masses[i]/total;
        if (u<cumulative) { oracle=i; break; }
      }
      require(chosen==oracle,"selector independent extended oracle");
    }
  }
}
struct Moments {
  std::uint64_t n=0; double mean=0,m2=0;
  void add(double x) { ++n; const double delta=x-mean; mean+=delta/n; m2+=delta*(x-mean); }
  double se() const { return std::sqrt(m2/(n-1)/n); }
};
void statistical_tests() {
  // Fixed before execution: 30000 paths per contract, C=2,4,8,16,
  // three H/sigma scenarios on both divisible M=64 and nondivisible M=17.
  // Compare paired corrections with strong CV at six SE + 1e-8, without tuning.
  for (unsigned steps : {17u,64u}) for (unsigned scenario=0;scenario<3;++scenario) {
    Contract c; c.steps=steps; c.barrier=std::array{80.,95.,99.}[scenario];
    c.volatility=scenario==2 ? .4 : .2;
    std::array<Moments,4> paired;
    const std::uint64_t seed=0x43b6c2a9ULL+scenario+steps*11;
    constexpr std::array counts={2u,4u,8u,16u};
    for (std::uint64_t path=0;path<30000;++path) {
      const auto baseline=sample(c,Method::bridge_cv,seed,path);
      for (unsigned i=0;i<counts.size();++i) {
        const auto s=sample_coarse(c,counts[i],seed,path);
        require(std::isfinite(s.value) && s.value>=0,"finite nonnegative coarse correction");
        paired[i].add(s.value-baseline.value);
        if (path<100) {
          const auto repeat=sample_coarse(c,counts[i],seed,path);
          require(std::bit_cast<std::uint64_t>(s.value)==std::bit_cast<std::uint64_t>(repeat.value) && same_work(s.work,repeat.work),"coarse reproducibility");
        }
      }
    }
    for (unsigned i=0;i<counts.size();++i) {
      require(std::abs(paired[i].mean)<=6*paired[i].se()+1e-8,"coarse/strong-CV six-SE agreement");
      std::cout<<"M="<<steps<<" H="<<c.barrier<<" C="<<counts[i]
               <<" difference="<<paired[i].mean<<" se="<<paired[i].se()<<'\n';
    }
  }
}
}
int main() try {
  endpoint_and_boundary_tests(); numerical_tests(); statistical_tests();
  std::cout<<"PASS "<<checks<<" coarse checks\n"; return 0;
} catch (const std::exception& e) { std::cerr<<"FAIL "<<e.what()<<'\n'; return 1; }

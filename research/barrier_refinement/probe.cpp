#include "core.hpp"
#include <bit>
#include <charconv>
#include <chrono>
#include <iomanip>
#include <iostream>
#include <string>
#include <string_view>

using namespace barrier_research;
template<class T> T number(std::string_view s) {
  T result{};
  const auto [end,error]=std::from_chars(s.data(),s.data()+s.size(),result);
  if (error!=std::errc{} || end!=s.data()+s.size()) throw std::invalid_argument("invalid numeric option");
  return result;
}
int main(int argc,char** argv) try {
  Contract c; std::uint64_t paths=20000,seed=20261016; unsigned replicates=3;
  for (int i=1;i<argc;i+=2) {
    const std::string_view option=argv[i];
    if (option=="--help") {
      std::cout<<"--paths N --replicates R --steps M --barrier H --strike K --volatility V --seed S\n";
      return 0;
    }
    if (i+1==argc) throw std::invalid_argument("missing option value");
    const std::string_view arg=argv[i+1];
    if (option=="--paths") paths=number<std::uint64_t>(arg);
    else if (option=="--replicates") replicates=number<unsigned>(arg);
    else if (option=="--steps") c.steps=number<unsigned>(arg);
    else if (option=="--barrier") c.barrier=number<double>(arg);
    else if (option=="--strike") c.strike=number<double>(arg);
    else if (option=="--volatility") c.volatility=number<double>(arg);
    else if (option=="--seed") seed=number<std::uint64_t>(arg);
    else throw std::invalid_argument("unknown option");
  }
  if (paths<2 || replicates==0) throw std::invalid_argument("require paths >= 2 and replicates >= 1");
  if (seed>std::numeric_limits<std::uint64_t>::max()-(replicates-1)) throw std::invalid_argument("replicate seed overflow");
  const auto before=std::chrono::steady_clock::now();
  const double baseline=continuous_call(c);
  const double baseline_seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-before).count();
  #if defined(__VERSION__)
  const std::string compiler=__VERSION__;
  #elif defined(_MSC_FULL_VER)
  const std::string compiler="MSVC "+std::to_string(_MSC_FULL_VER);
  #else
  const std::string compiler="unknown";
  #endif
  std::cerr<<"compiler="<<compiler<<" cplusplus="<<__cplusplus
           <<" fp=IEEE_double_strict_build_required baseline_timing=excluded baseline_seconds="
           <<std::setprecision(17)<<baseline_seconds<<" continuous_price="<<baseline<<'\n';
  std::cout<<"spot,strike,barrier,rate,dividend,volatility,maturity,steps,method,value_kind,replicate,seed,n,mean,total_price,sample_variance,standard_error,elapsed_seconds,normals,uniforms,bridge_steps,crossing_evals,checksum\n";
  constexpr std::array methods={Method::forward,Method::bridge_plain,Method::bridge_cv,Method::reflected_coin,Method::reflected_weight};
  constexpr std::array names={"forward","bridge_plain","bridge_cv","reflected_coin","reflected_weight"};
  std::cout<<std::setprecision(17);
  // Rotate and reverse the timing order across replicates without changing streams.
  for (unsigned rep=0;rep<replicates;++rep) for (std::size_t position=0;position<methods.size();++position) {
    const std::size_t k=(rep+(rep%2 ? methods.size()-position : position))%methods.size();
    double mean=0,m2=0; Work work; std::uint64_t checksum=1469598103934665603ULL;
    const auto start=std::chrono::steady_clock::now();
    for (std::uint64_t p=0;p<paths;++p) {
      const auto s=sample(c,methods[k],seed+rep,p);
      if (!std::isfinite(s.value)) throw std::runtime_error("nonfinite sample");
      const double delta=s.value-mean; mean+=delta/static_cast<double>(p+1); m2+=delta*(s.value-mean);
      work.normals+=s.work.normals; work.uniforms+=s.work.uniforms;
      work.bridge_steps+=s.work.bridge_steps; work.crossing_evals+=s.work.crossing_evals;
      checksum=(checksum^std::bit_cast<std::uint64_t>(s.value))*1099511628211ULL;
    }
    const double elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    const double variance=m2/static_cast<double>(paths-1);
    const bool correction=k>=2;
    std::cout<<c.spot<<','<<c.strike<<','<<c.barrier<<','<<c.rate<<','<<c.dividend<<','<<c.volatility<<','
      <<c.maturity<<','<<c.steps<<','<<names[k]<<','<<(correction ? "correction" : "payoff")<<','
      <<rep<<','<<seed+rep<<','<<paths<<','<<mean<<','<<mean+(correction ? baseline : 0)<<','
      <<variance<<','<<std::sqrt(variance/static_cast<double>(paths))<<','<<elapsed<<','
      <<work.normals<<','<<work.uniforms<<','<<work.bridge_steps<<','<<work.crossing_evals<<','<<checksum<<'\n';
  }
  return 0;
} catch (const std::exception& e) { std::cerr<<"error: "<<e.what()<<'\n'; return 1; }

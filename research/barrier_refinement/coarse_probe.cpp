#include "coarse.hpp"
#include <bit>
#include <charconv>
#include <chrono>
#include <iomanip>
#include <iostream>
#include <string>
#include <string_view>

using namespace barrier_research;
template<class T> T number(std::string_view text) {
  T value{}; const auto [end,error]=std::from_chars(text.data(),text.data()+text.size(),value);
  if (error!=std::errc{} || end!=text.data()+text.size()) throw std::invalid_argument("invalid numeric option");
  return value;
}
int main(int argc,char** argv) try {
  Contract c; std::uint64_t paths=20000,seed=20261016; unsigned replicates=3;
  for (int i=1;i<argc;i+=2) {
    const std::string_view option=argv[i];
    if (option=="--help") {
      std::cout<<"--paths N --replicates R --steps M --barrier H --strike K --volatility V --seed S\n"; return 0;
    }
    if (i+1==argc) throw std::invalid_argument("missing option value");
    const std::string_view argument=argv[i+1];
    if (option=="--paths") paths=number<std::uint64_t>(argument);
    else if (option=="--replicates") replicates=number<unsigned>(argument);
    else if (option=="--steps") c.steps=number<unsigned>(argument);
    else if (option=="--barrier") c.barrier=number<double>(argument);
    else if (option=="--strike") c.strike=number<double>(argument);
    else if (option=="--volatility") c.volatility=number<double>(argument);
    else if (option=="--seed") seed=number<std::uint64_t>(argument);
    else throw std::invalid_argument("unknown option");
  }
  if (paths<2 || replicates==0) throw std::invalid_argument("require paths>=2 and replicates>=1");
  if (seed>std::numeric_limits<std::uint64_t>::max()-(replicates-1)) throw std::invalid_argument("replicate seed overflow");
  const auto baseline_start=std::chrono::steady_clock::now();
  const double baseline=continuous_call(c);
  const double baseline_seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-baseline_start).count();
  // 0 labels the mandatory frozen full-grid CV benchmark, not a coarse grid.
  std::vector<unsigned> candidates={0};
  for (unsigned count : {1u,2u,4u,8u,16u,64u,c.steps})
    if (count<=c.steps && std::find(candidates.begin(),candidates.end(),count)==candidates.end())
      candidates.push_back(count);
  #if defined(__VERSION__)
  const std::string compiler=__VERSION__;
  #elif defined(_MSC_FULL_VER)
  const std::string compiler="MSVC "+std::to_string(_MSC_FULL_VER);
  #else
  const std::string compiler="unknown";
  #endif
  std::cerr<<"compiler="<<compiler<<" cplusplus="<<__cplusplus
           <<" fp=IEEE_double_strict_build_required baseline_timing=excluded baseline_seconds="
           <<std::setprecision(17)<<baseline_seconds<<" continuous_price="<<baseline
           <<" coarse_rule=floor(k*steps/C) selector_purpose=5\n";
  std::cout<<"spot,strike,barrier,rate,dividend,volatility,maturity,steps,method,coarse_intervals,value_kind,replicate,seed,n,mean,total_price,sample_variance,standard_error,elapsed_seconds,normals,uniforms,bridge_steps,crossing_evals,checksum\n";
  std::cout<<std::setprecision(17);
  for (unsigned rep=0;rep<replicates;++rep) for (std::size_t position=0;position<candidates.size();++position) {
    const auto index=(rep+(rep%2 ? candidates.size()-position : position))%candidates.size();
    const unsigned count=candidates[index];
    double mean=0,m2=0; Work work; std::uint64_t checksum=1469598103934665603ULL;
    const auto start=std::chrono::steady_clock::now();
    for (std::uint64_t path=0;path<paths;++path) {
      const auto s=count==0 ? sample(c,Method::bridge_cv,seed+rep,path) : sample_coarse(c,count,seed+rep,path);
      if (!std::isfinite(s.value)) throw std::runtime_error("nonfinite correction");
      const double delta=s.value-mean; mean+=delta/static_cast<double>(path+1); m2+=delta*(s.value-mean);
      work.normals+=s.work.normals; work.uniforms+=s.work.uniforms;
      work.bridge_steps+=s.work.bridge_steps; work.crossing_evals+=s.work.crossing_evals;
      checksum=(checksum^std::bit_cast<std::uint64_t>(s.value))*1099511628211ULL;
    }
    const double elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    const double variance=m2/static_cast<double>(paths-1);
    std::cout<<c.spot<<','<<c.strike<<','<<c.barrier<<','<<c.rate<<','<<c.dividend<<','
      <<c.volatility<<','<<c.maturity<<','<<c.steps<<','<<(count==0 ? "bridge_cv" : "coarse_last_hit")<<','
      <<count<<",correction,"<<rep<<','<<seed+rep<<','<<paths<<','<<mean<<','<<baseline+mean<<','
      <<variance<<','<<std::sqrt(variance/static_cast<double>(paths))<<','<<elapsed<<','
      <<work.normals<<','<<work.uniforms<<','<<work.bridge_steps<<','<<work.crossing_evals<<','<<checksum<<'\n';
  }
  return 0;
} catch (const std::exception& e) { std::cerr<<"error: "<<e.what()<<'\n'; return 1; }

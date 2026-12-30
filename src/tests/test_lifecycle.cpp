#include <simd_mc/structured/lifecycle.hpp>
#include <cassert>
#include <cmath>
#include <stdexcept>
using namespace simd_mc::structured;
using namespace std::chrono;
int main() {
    auto d = [](int y, unsigned m, unsigned day) { return sys_days{year{y}/month{m}/std::chrono::day{day}}; };
    DatedPhoenixTerms t{.terms = {.reference_spots={100}, .observation_times={}, .payment_times={}, .coupon_barriers={.8,.8,.8}, .coupon_rates={.02,.03,.04}, .autocall_barriers={0,1,0}, .notional=100, .downside_barrier=.6, .memory=true},
        .observation_dates={d(2024,1,1),d(2025,1,1),d(2026,1,1)}, .payment_dates={d(2024,1,5),d(2025,1,5),d(2026,1,5)}};
    Market m{.spots={100},.volatilities={0},.dividend_yields={0},.correlation={{1}},.rate=0};
    bool single_rejected = false;
    try { price_phoenix_lifecycle(t,d(2024,6,1),{{d(2024,1,1),{70}}},m,1024); }
    catch (const std::invalid_argument&) { single_rejected = true; }
    assert(single_rejected);
    t.terms.reference_spots = {100,100};
    m = Market{{100,100},{0,0},{0,0},{{1,.3},{.3,1}},0};
    auto q = price_phoenix_lifecycle(t,d(2024,6,1),{{d(2024,1,1),{70,70}}},m,1024,42,1);
    assert(std::abs(q.value-105)<1e-10 && q.known_unpaid_pv==0 && q.std_error==0);
    auto pending = price_phoenix_lifecycle(t,d(2024,1,1),{{d(2024,1,1),{90,90}}},m,1024);
    assert(!pending.terminated && std::abs(pending.known_unpaid_pv-2)<1e-10 && std::abs(pending.value-105)<1e-10);
    auto called = price_phoenix_lifecycle(t,d(2025,1,1),{{d(2024,1,1),{70,70}},{d(2025,1,1),{100,100}}},m,1024);
    assert(called.terminated && std::abs(called.known_unpaid_pv-105)<1e-10 && called.std_error==0);
    auto paid = price_phoenix_lifecycle(t,d(2025,1,5),{{d(2024,1,1),{70,70}},{d(2025,1,1),{100,100}},{d(2026,1,1),{}}},m,1024);
    assert(paid.terminated && paid.value==0);
    bool threw=false; try { price_phoenix_lifecycle(t,d(2025,1,1),{{d(2024,1,1),{70,70}}},m,1024); } catch(const std::invalid_argument&) { threw=true; } assert(threw);
    m.rate=.1;
    auto discounted = price_phoenix_lifecycle(t,d(2025,1,1),{{d(2024,1,1),{70,70}},{d(2025,1,1),{100,100}}},m,1024);
    assert(std::abs(discounted.value - 105 * std::exp(-.1 * 4 / 365)) < 1e-10);
    auto mature = price_phoenix_lifecycle(t,d(2026,1,1),{{d(2024,1,1),{70,70}},{d(2025,1,1),{70,70}},{d(2026,1,1),{50,50}}},m,1024);
    assert(mature.terminated && std::abs(mature.value - 50 * std::exp(-.1 * 4 / 365)) < 1e-10);
    m.volatilities={-1,0}; threw=false;
    try { price_phoenix_lifecycle(t,d(2025,1,5),{{d(2024,1,1),{70,70}},{d(2025,1,1),{100,100}}},m,1024); } catch(const std::invalid_argument&) { threw=true; } assert(threw);
    m.volatilities={.3,.3};
    auto uncertain=price_phoenix_lifecycle(t,d(2024,6,1),{{d(2024,1,1),{70,70}}},m,4096,42,1);
    auto parallel=price_phoenix_lifecycle(t,d(2024,6,1),{{d(2024,1,1),{70,70}}},m,4096,42,4);
    assert(uncertain.std_error>0 && uncertain.value==parallel.value && uncertain.std_error==parallel.std_error);
    Market m2{.spots={55,55},.volatilities={0,0},.dividend_yields={0,0},.correlation={{1,.3},{.3,1}},.rate=.4};
    PhoenixFixings history{{d(2024,1,1),{70,70}}};
    auto vector = simd::price_phoenix_lifecycle(t,d(2024,6,1),history,m2,4096,42,1);
    assert(std::abs(vector.value - 109 * std::exp(-.4 * double((d(2026,1,5)-d(2024,6,1)).count()) / 365)) < 1e-10); // first future coupon fails, then memory is paid at maturity
    auto known = simd::price_phoenix_lifecycle(t,d(2025,1,1),
        {{d(2024,1,1),{70,70}},{d(2025,1,1),{100,100}}},m2,4096);
    auto default_known = price_phoenix_lifecycle(t,d(2025,1,1),
        {{d(2024,1,1),{70,70}},{d(2025,1,1),{100,100}}},m2,4096);
    assert(known.terminated && known.value==default_known.value && known.known_unpaid_pv==default_known.known_unpaid_pv && known.std_error==0);
    auto pending2 = simd::price_phoenix_lifecycle(t,d(2024,1,1),{{d(2024,1,1),{90,90}}},m2,4096);
    assert(pending2.known_unpaid_pv == 2 * std::exp(-.4 * 4 / 365));
    auto settled2 = simd::price_phoenix_lifecycle(t,d(2024,1,5),{{d(2024,1,1),{90,90}}},m2,4096);
    assert(settled2.known_unpaid_pv == 0);
    // The historical missed coupon carries forward, and the future call uses
    // the premium belonging to that date after the historical schedule is trimmed.
    auto premium_terms = t;
    premium_terms.terms.autocall_premium_rates = {.7, .1, .2};
    Market premium_market{.spots={100,100},.volatilities={0,0},.dividend_yields={0,0},.correlation={{1,0},{0,1}},.rate=0};
    auto premium_vector = simd::price_phoenix_lifecycle(premium_terms,d(2024,6,1),history,premium_market,1024);
    assert(std::abs(premium_vector.value - 115) < 1e-10);
    auto premium_known = price_phoenix_lifecycle(premium_terms,d(2025,1,1),
        {{d(2024,1,1),{70,70}},{d(2025,1,1),{100,100}}},premium_market,1024);
    assert(premium_known.terminated && std::abs(premium_known.known_unpaid_pv - 115) < 1e-10);
    auto no_memory = t; no_memory.terms.memory = false;
    auto plain = simd::price_phoenix_lifecycle(no_memory,d(2024,6,1),history,m2,4096);
    assert(std::abs(plain.value - 104 * std::exp(-.4 * double((d(2026,1,5)-d(2024,6,1)).count()) / 365)) < 1e-10);
    m2.spots={90,95}; m2.volatilities={.25,.3}; m2.rate=.03;
    vector = simd::price_phoenix_lifecycle(t,d(2024,6,1),history,m2,100000,17,1);
    // Double-precision reference at f2cee80, 100,000 paths, seed 17.
    assert(std::abs(91.34004132043454 - vector.value) < 5 * std::hypot(0.06617166603781353, vector.std_error));
    auto automatic = price_phoenix_lifecycle(t,d(2024,6,1),history,m2,100000,17,1);
    assert(automatic.value == vector.value && automatic.std_error == vector.std_error);
    auto huge = t; huge.terms.notional = 1e100;
    bool default_rejected = false;
    try { (void)price_phoenix_lifecycle(huge,d(2024,6,1),history,m2,1025,17,1); }
    catch (const std::invalid_argument&) { default_rejected = true; }
    assert(default_rejected);
    bool huge_rejected = false;
    try { (void)simd::price_phoenix_lifecycle(huge,d(2024,6,1),history,m2,1025,17,1); }
    catch (const std::invalid_argument&) { huge_rejected = true; }
    assert(huge_rejected);
    threw=false; try { simd::price_phoenix_lifecycle(t,d(2025,1,1),history,m2,1024); } catch(const std::invalid_argument&) { threw=true; } assert(threw);
    threw=false; try { simd::price_phoenix_lifecycle(t,d(2025,1,5),{{d(2024,1,1),{70}},{d(2025,1,1),{100}}},m,1024); } catch(const std::invalid_argument&) { threw=true; } assert(threw);

}

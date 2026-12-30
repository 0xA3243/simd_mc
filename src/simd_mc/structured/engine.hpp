#pragma once

#include "engine_simd.hpp"
#include <concepts>
#include <type_traits>

namespace simd_mc::structured {

template<class Product>
concept SimdProduct = std::same_as<Product, Phoenix> || std::same_as<Product, Rainbow>;

// Keep the product-based API on the same validation and execution path as
// the terms-based SIMD APIs. General products must opt into scalar::price.
template<SimdProduct Product>
std::vector<QuoteResult> price(const Market& market, const std::vector<Product>& products,
                               std::size_t paths, std::uint64_t seed = 42, int workers = 0) {
    using Terms = std::conditional_t<std::same_as<Product, Phoenix>, PhoenixTerms, RainbowTerms>;
    std::vector<Terms> terms;
    terms.reserve(products.size());
    for (const auto& product : products) terms.push_back(product.terms());
    if constexpr (std::same_as<Product, Phoenix>)
        return simd::price_phoenix(market, std::move(terms), paths, seed, workers);
    else
        return simd::price_rainbow(market, std::move(terms), paths, seed, workers);
}

} // namespace simd_mc::structured

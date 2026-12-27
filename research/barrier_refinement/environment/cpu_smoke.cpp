#include <cstdint>
#include <iostream>

int main() {
    constexpr std::uint32_t a = 0x12345678u;
    constexpr std::uint32_t b = 0x9abcdef0u;
    constexpr std::uint32_t expected = 0xacf13568u;
    const auto sum = a + b;
    if (sum != expected) return 1;
    std::cout << "arithmetic-smoke=PASS sum=0x" << std::hex << sum << '\n';
}

#ifndef MML_SIMPLE_WIDTH_H
#define MML_SIMPLE_WIDTH_H

using Branch128 = boost::multiprecision::uint128_t;
template<class W>
using BranchProduct = std::conditional_t<std::is_same_v<W, std::uint64_t>, Branch128,
    std::conditional_t<std::is_same_v<W, Branch128>, boost::multiprecision::uint256_t, Integer>>;

// The first 53 significant bits and the power of two are both exactly
// representable in binary64. Dropping the remaining bits costs < 2^-52
// relative error for positive integers; the comparison filter allows for it.
inline double bounded_double(const Branch128& value) {
    const std::uint64_t hi = static_cast<std::uint64_t>(value >> 64);
    if (!hi) return static_cast<double>(static_cast<std::uint64_t>(value));
    const int shift = 12 + static_cast<int>(boost::multiprecision::msb(hi));
    return std::ldexp(static_cast<double>(static_cast<std::uint64_t>(value >> shift)), shift);
}

#endif

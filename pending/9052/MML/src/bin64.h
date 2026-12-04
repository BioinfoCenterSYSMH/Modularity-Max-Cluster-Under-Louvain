#pragma once
#include <algorithm>
#include <array>
#include <cstdint>

namespace bin64 {

using Word = std::uint64_t;
struct Pair { Word low, high; };
using Product = std::array<Word, 4>; // low word first

// GCC/Clang for x86-64 lower this primitive to one mulq. The wide type only
// exposes both halves of that 64x64 instruction. All carry/align/compare
// operations below use ordinary 64-bit unsigned words.
inline Pair multiply_word(Word a, Word b) {
    const unsigned __int128 p = static_cast<unsigned __int128>(a) * b;
    return {static_cast<Word>(p), static_cast<Word>(p >> 64)};
}

inline unsigned add_to(Word& a, Word b) {
    const Word previous = a;
    a += b;
    return a < previous;
}

inline Product multiply(Pair a, Pair b) {
    const Pair ll = multiply_word(a.low, b.low);
    const Pair hl = multiply_word(a.high, b.low);
    const Pair lh = multiply_word(a.low, b.high);
    const Pair hh = multiply_word(a.high, b.high);
    Word second = ll.high;
    unsigned carry = add_to(second, hl.low);
    carry += add_to(second, lh.low);
    Word third = hh.low;
    unsigned final_carry = add_to(third, hl.high);
    final_carry += add_to(third, lh.high);
    final_carry += add_to(third, carry);
    return {ll.low, second, third, hh.high + final_carry};
}

inline unsigned top_word(const Product& a) {
    return a[3] ? 3 : a[2] ? 2 : a[1] ? 1 : 0;
}

inline unsigned highest_bit(const Product& a, unsigned top) {
    return top * 64 + 63 - static_cast<unsigned>(__builtin_clzll(a[top]));
}

// Read one shifted word. The caller aligns highest set bits before asking,
// so no nonzero word is lost above word 3.
inline Word shifted_word(const Product& a, unsigned i, unsigned shift) {
    const unsigned below = shift / 64;
    if (i < below) return 0;
    const unsigned j = i - below, offset = shift % 64;
    if (!offset) return a[j];
    const Word low = j ? a[j-1] >> (64 - offset) : 0;
    return (a[j] << offset) | low;
}

// Positive inputs. Returns the bin for the largest 2^h at which an edge
// residual is strictly positive; equality at the threshold goes left.
inline unsigned positive_bin(Pair B, Pair w, Pair du, Pair dv) {
    const Product observed = multiply(B, w);
    const Product expected = multiply(du, dv);
    const unsigned observed_top = top_word(observed);
    const unsigned a = highest_bit(observed, observed_top);
    const unsigned b = highest_bit(expected, top_word(expected));
    if (a < b) return 0;
    unsigned shift = a - b;
    if (shift >= 65) return 64;
    for (int i = static_cast<int>(observed_top); i >= 0; --i) {
        const Word comparable = shifted_word(expected, static_cast<unsigned>(i), shift);
        if (observed[i] > comparable) return std::min(64u, shift + 1);
        if (observed[i] < comparable) break;
    }
    return std::min(64u, shift);
}

} // namespace bin64

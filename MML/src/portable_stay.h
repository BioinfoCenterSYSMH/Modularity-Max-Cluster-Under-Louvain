#ifndef MML_PORTABLE_STAY_H
#define MML_PORTABLE_STAY_H

// A one-byte certificate for a node whose source has strictly more link
// weight than any other candidate. Units cancel in gap / degree, so a
// reduced wide-root row must use its equally reduced moving degree.
namespace portable_stay {
inline Branch128 volume_limit(const Integer& num, const Integer& den) {
    if (num==0) return std::numeric_limits<Branch128>::max();
    // A downward cap can only reject extra certificates.
    Integer inverse=den/num;
    if (inverse==0) return 0;
    if (boost::multiprecision::msb(inverse)>=128) return std::numeric_limits<Branch128>::max();
    return inverse.convert_to<Branch128>();
}
template<class W>
unsigned char encode(const W& degree, const W& source, const W& rival) {
    if (source<=rival || degree==0) return 0;
    const W gap=source-rival;
    // gap <= degree. The shifted intermediate has the same leading-bit
    // position as degree, so it still fits in the input word.
    unsigned k=boost::multiprecision::msb(degree)-boost::multiprecision::msb(gap);
    if ((gap<<k)<degree) ++k;
    return static_cast<unsigned char>(k+1);
}
template<class W>
bool accepts(unsigned char code, const W& remaining, const Branch128* finite_limit) {
    if (!code) return false;
    if (!remaining) return true; // zero slope even at the unbounded right side
    if (!finite_limit) return false;
    const unsigned shift=code-1;
    if (shift>=128) return false;
    return remaining<=(*finite_limit>>shift);
}
} // namespace portable_stay
#endif

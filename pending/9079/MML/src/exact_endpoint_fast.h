#ifndef MML_EXACT_ENDPOINT_FAST_H
#define MML_EXACT_ENDPOINT_FAST_H

// Compare intercept_difference*q with volume_difference*d*p using signs
// and positive magnitudes only. Caller keeps its original one-sided and
// persistent tie rules. Products that might overflow the fixed-width type
// continue through the caller's unlimited-integer calculation.
namespace mml_exact_endpoint {
enum class Route : unsigned { unlimited=0, signed_or_separated=1, fixed128=2, fixed256=3 };

template<class W>
inline int cmp(const W& a, const W& b) { return (a>b)-(a<b); }

// All arguments are nonnegative; p/q is the already-normalized resolution
// divided by T, q>0. This function is only entered after the binary64
// interval filter fails. It initializes no state on the common fast route.
template<class W>
inline Route order(const W& w, const W& oldw, const W& v, const W& oldv,
                   const W& d, const Integer& p, const Integer& q, int& result) {
    const int se=cmp(w,oldw);
    const int sv=(d==0 || p==0) ? 0 : cmp(v,oldv);
    if (se!=sv || se==0) {
        result=se==sv ? 0 : se<sv ? -1 : 1;
        return Route::signed_or_separated;
    }
    // Here se==sv!=0; only compare the two nonzero absolute products.
    const W dw=se>0 ? w-oldw : oldw-w;
    const W dv=sv>0 ? v-oldv : oldv-v;
    const std::uint64_t l=std::uint64_t(boost::multiprecision::msb(dw))+boost::multiprecision::msb(q);
    const std::uint64_t r=std::uint64_t(boost::multiprecision::msb(dv))+boost::multiprecision::msb(d)+boost::multiprecision::msb(p);
    // For two positive factors the product's top bit index lies in [l,l+1].
    // For three factors it lies in [r,r+2]. The strict comparison matters.
    if (l>r+2 || r>l+1) {
        result=(l>r+2 ? se : -se);
        return Route::signed_or_separated;
    }
    const auto top=std::max(l+1,r+2);
    if (top<128) {
        using F=boost::multiprecision::uint128_t;
        const F left=F(dw)*F(q), right=F(dv)*F(d)*F(p);
        result=se*cmp(left,right);
        return Route::fixed128;
    }
    if (top<256) {
        using F=boost::multiprecision::uint256_t;
        const F left=F(dw)*F(q), right=F(dv)*F(d)*F(p);
        result=se*cmp(left,right);
        return Route::fixed256;
    }
    return Route::unlimited;
}
} // namespace mml_exact_endpoint
#endif

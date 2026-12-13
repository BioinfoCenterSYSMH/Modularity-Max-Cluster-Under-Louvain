#ifndef MML_MAJORITY_STAY_H
#define MML_MAJORITY_STAY_H
namespace portable_stay {
// Normal dyadic codes are 1..129 (up to 128-bit degree). 255 is reserved
// inside OrderedStayBlocks. These two *row* tags identify why a code exists.
constexpr unsigned char majority_half=253, majority_full=254;
inline bool is_majority(unsigned char c) { return c==majority_half || c==majority_full; }
inline unsigned char strength(unsigned char c) {
    return c==majority_full ? 1 : c==majority_half ? 2 : c;
}
template<class W> unsigned char from_inside(const W& d,const W& own) {
    // All incident primitive weights are nonnegative. The largest external
    // community cannot receive more than the sum of ALL external weights.
    if (!d || own>d) return 0;
    const W external=d-own;
    if (!external) return majority_full;
    return external <= (d>>2) ? majority_half : 0;
}
inline bool should_install(unsigned char old,unsigned char fresh) {
    // Prefer the independent proof on equal strength. An existing strictly
    // stronger trained certificate is retained only while still valid.
    return fresh && fresh!=old && (!old || strength(fresh)<=strength(old));
}
}
#endif

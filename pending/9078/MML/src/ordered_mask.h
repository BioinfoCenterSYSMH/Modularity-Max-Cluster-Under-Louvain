#ifndef MML_ORDERED_MASK_H
#define MML_ORDERED_MASK_H
namespace portable_stay {
// A finite upper resolution h gives limit=floor(T/h), clamped downwards.
// A row with v<=2 certifies gap>=d/2, and needs V_source-d <= limit/2.
// One monotone upper bound on ALL current volumes is enough for every
// such row. If it is too loose, keep the original 8-row and per-row path.
// The bit at u is maintained only by the same invalidation hooks as stay_code.
inline bool ordered_mask_enabled() {
    static const bool enabled=[](){const char* p=std::getenv("MML_DISABLE_ORDERED_MASK");
        return !(p && p[0]=='1' && !p[1]);}();
    return enabled;
}
inline bool lockstep_mask_enabled() {
    static const bool enabled=[](){const char* p=std::getenv("MML_DISABLE_LOCKSTEP_MASK");
        return !(p && p[0]=='1' && !p[1]);}();
    return enabled;
}
inline unsigned trailing_ones_64(std::uint64_t x) {
    if (~x==0) return 64;
#if defined(__GNUC__) || defined(__clang__)
    return static_cast<unsigned>(__builtin_ctzll(~x));
#else
    unsigned n=0; while(x&1u){++n;x>>=1;} return n;
#endif
}
template<class W> class OrderedMask {
    struct Word { std::uint64_t at_least_half{}, full{}; };
    std::vector<Word> bits;
    W upper{};
public:
    OrderedMask()=default;
    OrderedMask(std::size_t n,const std::vector<W>& initial) {
        // With <64 units the original scanner is already cheap.
        if(n>=64 && ordered_mask_enabled()) {
            bits.resize((n+63)/64);
            upper=*std::max_element(initial.begin(),initial.end());
        }
    }
    template<class Bytes> void charge(Bytes& bytes) const { bytes.array(bits); }
    void changed(unsigned u,unsigned char old_c,unsigned char new_c) {
        if(bits.empty()) return;
        const unsigned old=portable_stay::strength(old_c), next=portable_stay::strength(new_c);
        const std::uint64_t b=std::uint64_t(1)<<(u&63);
        auto& word=bits[u>>6];
        if((old>0&&old<=2)!=(next>0&&next<=2)) word.at_least_half^=b;
        if((old==1)!=(next==1)) word.full^=b;
    }
    void account(const W& v) { if (!bits.empty() && v>upper) upper=v; }
    unsigned run(unsigned u,const Branch128* limit,const Branch128* half) const {
        if(bits.empty() || !limit) return 0;
        const auto& word=bits[u>>6];
        std::uint64_t b=word.at_least_half>>(u&63);
        if(!(b&1)) return 0;
        if(upper>*half) {
            if(upper>*limit) return 0;
            b=word.full>>(u&63);
        }
        // No set tail bit can refer to a nonexistent node. Never jump over
        // a 64-unit boundary, hence also preserve every 256-unit poll.
        return trailing_ones_64(b);
    }
};
}
#endif

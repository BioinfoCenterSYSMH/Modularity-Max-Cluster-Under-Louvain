#ifndef MML_SKIP_BLOCK_H
#define MML_SKIP_BLOCK_H

// All arrays are private to the current branch. A block may be skipped only
// in the ordinary ordered scanner (including its prefix continuations).
// Individual lanes in the paired/multi walkers maintain their original lockstep.
namespace portable_stay {
constexpr unsigned block_width=8;
template<class W>
struct Block { W max_remaining{}, at{}; unsigned char worst=255; };

template<class W>
class OrderedStayBlocks {
    std::vector<Block<W>> blocks;
    W growth{};
public:
    explicit OrderedStayBlocks(std::size_t n=0):blocks(n/block_width) {}
    template<class Bytes> void charge(Bytes& bytes) const { bytes.array(blocks); }
    // Call after any node in this block changes its adjacency-based certificate.
    void retest(unsigned u) {
        const auto b=u/block_width;
        if (b<blocks.size()) blocks[b].worst=0;
    }
    void moved(const W& degree) {
        if (degree>std::numeric_limits<W>::max()-growth) {
            // A refreshed anchor always starts on the new clock. Entries with
            // worst==255 are known to contain a row with no certificate.
            for (auto& b:blocks) if (b.worst!=255) b.worst=0;
            growth=0;
        }
        growth+=degree;
    }
    template<class Code,class Remaining>
    bool skip(unsigned first,const Branch128* limit,Code code,Remaining remaining) {
        if ((first&(block_width-1))!=0 || first/block_width>=blocks.size()) return false;
        auto& b=blocks[first/block_width];
        if (b.worst==255) return false;
        if (b.worst) {
            // A group's volume grows by at most all the degree moved into
            // groups since the anchor (including transfers outside this block).
            const W extra=growth-b.at;
            if (extra<=std::numeric_limits<W>::max()-b.max_remaining) {
                const W upper=b.max_remaining+extra;
                if (accepts(b.worst,upper,limit)) return true;
            }
            if (!extra) return false;
        }
        unsigned char worst=0;
        W max_remaining=0;
        for (unsigned u=first;u<first+block_width;++u) {
            const auto c=code(u);
            if (!c) { b.worst=255; return false; }
            worst=std::max(worst,c);
            max_remaining=std::max(max_remaining,remaining(u));
        }
        b.worst=worst; b.at=growth; b.max_remaining=max_remaining;
        return accepts(worst,max_remaining,limit);
    }
};
}
#endif

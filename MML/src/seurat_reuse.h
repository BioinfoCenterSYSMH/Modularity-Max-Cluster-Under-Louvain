#ifndef MML_SEURAT_REUSE_H
#define MML_SEURAT_REUSE_H
#include "seurat_trace.h"
#include <cstddef>
#include <cstdint>
#include <vector>
#include <optional>
#include <limits>

namespace mml_s55 {
struct ReuseStats {
    using Count=std::uint64_t;
    Count hits=0, starts=0, closed_hits=0, right_resumes=0, point_resumes=0;
    Count replay_moves=0, prefix_visits=0, evaluated=0, arc_reads=0, moves=0;
    Count stable_skips=0, skip_runs=0, notices=0, graph_hits=0, coarse_stops=0;
    Count overflow=0, contractions=0;
    ReuseStats& operator+=(const ReuseStats& b) {
        hits+=b.hits; starts+=b.starts; closed_hits+=b.closed_hits;
        right_resumes+=b.right_resumes; point_resumes+=b.point_resumes;
        replay_moves+=b.replay_moves; prefix_visits+=b.prefix_visits;
        evaluated+=b.evaluated; arc_reads+=b.arc_reads; moves+=b.moves;
        stable_skips+=b.stable_skips; skip_runs+=b.skip_runs; notices+=b.notices;
        graph_hits+=b.graph_hits; coarse_stops+=b.coarse_stops;
        overflow+=b.overflow; contractions+=b.contractions;
        return *this;
    }
};

// One tape per cached start. A cursor always refers to the state BEFORE
// removing the current node. A stay restores the stack and changes no labels.
struct Tape {
    struct Move { int u, to; };
    struct Frame { std::size_t end; std::uint64_t visits; };
    struct Cursor { std::size_t frame, offset; int pos, stable; std::uint64_t visits; };
    struct Record { Integer num, den; Cursor cursor; };
    std::vector<Move> moves;
    std::vector<Frame> frames;
    std::vector<Record> records;
    std::optional<Cursor> point;
    bool valid = true;
};

struct Continuation {
    ReuseStats& stats;
    const bool fast;
    Tape* tape;
    bool writing;
    const std::size_t max_moves;
    std::optional<Tape::Cursor> resume;
    std::size_t frame=0;
    bool end_closed=false;
    std::uint64_t price=~std::uint64_t(0);
    static constexpr std::uint64_t scale=std::uint64_t(1)<<32;

    Continuation(ReuseStats& s, bool enabled, Tape* t, Trace& trace, int n, bool reuse)
        : stats(s), fast(enabled), tape(t), writing(t && trace.right),
          max_moves(std::max<std::size_t>(1024, std::size_t(10)*n)) {
        ++stats.starts;
        if (!reuse || !tape || !tape->valid) return;
        if (!writing) {
            resume=tape->point;
            if (resume) ++stats.point_resumes;
            return;
        }
        if (tape->records.empty()) return;
        resume=tape->records.back().cursor;
        tape->records.pop_back();
        tape->frames.resize(resume->frame);
        tape->moves.resize(resume->offset);
        tape->point.reset();
        // Older records are still live. Ignoring one could miss a split
        // before the next breakpoint discovered by the recomputed suffix.
        if (!tape->records.empty()) {
            const auto& r=tape->records.back();
            trace.bound(r.num,r.den);
        }
        ++stats.right_resumes;
    }
    void disable() {
        ++stats.overflow;
        tape->valid=false;
        writing=false;
    }
    std::size_t begin() const { return frame==0 ? 0 : tape->frames[frame-1].end; }
    Tape::Cursor cursor(int pos, int stable, std::uint64_t visits) const {
        return {frame,tape->moves.size(),pos,stable,visits};
    }
    void move(int u, int c) {
        if (tape->moves.size()>=max_moves) disable();
        else tape->moves.push_back({u,c});
    }
    void finish(std::uint64_t visits) {
        if (writing) {
            if (tape->frames.size()>=4096) disable();
            else tape->frames.push_back({tape->moves.size(),visits});
        }
        ++frame;
    }
    void record(const Integer& num,const Integer& den,int pos,int stable,std::uint64_t visits) {
        if (tape->records.size()>=2048) disable();
        else tape->records.push_back({num,den,cursor(pos,stable,visits)});
    }
    // ceil(2^32 * r_hi * B * M / A) bounds the cost of any mass
    // change. For degree-based masses, M=A and B=1.
    void set_price(const Integer& num,const Integer& den,const Integer& factor) {
        const Integer p=((num*factor<<32)+den-1)/den;
        price=p>=std::numeric_limits<std::uint64_t>::max()
            ? ~std::uint64_t(0) : p.convert_to<std::uint64_t>();
    }
    void init_price(const Trace& t,const Integer& factor) {
        if (!t.right) set_price(t.numerator_at_start(),t.denominator_at_start(),factor);
        else if (tape && resume && !tape->records.empty()) {
            const auto& r=tape->records.back();
            set_price(r.num,r.den,factor);
        }
    }
};
} // namespace mml_s55
#endif

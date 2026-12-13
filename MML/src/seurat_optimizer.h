#ifndef MML_SEURAT_OPTIMIZER_H
#define MML_SEURAT_OPTIMIZER_H

// Exact-arithmetic adaptation of Seurat 5.5.0 src/ModularityOptimizer.cpp
// and src/RModularityOptimizer.cpp, based on the Java
// Modularity Optimizer by Ludo Waltman and Nees Jan van Eck.
// https://github.com/satijalab/seurat/tree/v5.5.0/src
//
// Original Seurat code: Copyright (c) 2021 Seurat authors. MIT License.
// Permission is hereby granted, free of charge, to any person obtaining a
// copy of this software and associated documentation files (the "Software"),
// to deal in the Software without restriction, including without limitation
// the rights to use, copy, modify, merge, publish, distribute, sublicense,
// and/or sell copies of the Software, and to permit persons to whom the
// Software is furnished to do so, subject to the following conditions:
// The above copyright notice and this permission notice shall be included in
// all copies or substantial portions of the Software.
// THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
// IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
// FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL
// THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
// LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING
// FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER
// DEALINGS IN THE SOFTWARE.
#include "seurat_trace.h"
#include "seurat_row.h"
#include "seurat_cap.h"
#include "seurat_reuse.h"
#include "interval_threads.h"
#include <algorithm>
#include <cstdint>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <vector>

namespace mml_s55 {

class JavaRandom {
    static constexpr std::uint64_t multiplier = 0x5deece66dULL;
    static constexpr std::uint64_t mask = (1ULL << 48) - 1;
    std::uint64_t seed;

    std::uint32_t next31() {
        seed = (seed * multiplier + 11) & mask;
        return static_cast<std::uint32_t>(seed >> 17);
    }

    int next_int(int bound) {
        const auto n = static_cast<std::uint32_t>(bound);
        if ((n & (n - 1)) == 0)
            return static_cast<int>((static_cast<std::uint64_t>(n) * next31()) >> 31);
        std::uint32_t bits, value;
        do {
            bits = next31();
            value = bits % n;
            // Java tests the sign after a signed 32-bit addition. Unsigned
            // arithmetic gives the same rejection without signed overflow.
        } while (bits - value + (n - 1) >= (1U << 31));
        return static_cast<int>(value);
    }

public:
    explicit JavaRandom(int initial) : seed((static_cast<std::uint64_t>(initial) ^ multiplier) & mask) {}
    std::uint64_t state() const { return seed; }

    std::vector<int> permutation(int n) {
        std::vector<int> order(n);
        std::iota(order.begin(), order.end(), 0);
        // The original draws from [0,n) on every iteration, including the last.
        for (int i = 0; i < n; ++i) std::swap(order[i], order[next_int(n)]);
        return order;
    }
};

template<class Weight>
class LouvainOptimizer {
    using Labels = std::vector<int>;
    struct Arc { int neighbor; Weight weight; };
    struct Level {
        std::vector<std::vector<Arc>> adj;
        std::vector<Weight> mass;
        explicit Level(int n) : adj(n), mass(n) {}
        int size() const { return static_cast<int>(adj.size()); }
    };
    struct Clustering {
        Labels id;
        int count;
        explicit Clustering(int n) : id(n), count(n) { std::iota(id.begin(), id.end(), 0); }
    };
    struct Score {
        Integer observed, penalty;
    };
    struct StartResult {
        Clustering partition;
        Score score;
        JavaRandom after;
        bool eligible;
    };
    Level original;
    Integer penalty_factor=1;
    // In the common integer gain, each edge sum is multiplied by edge_factor;
    // each product of cluster masses is multiplied by mass_factor and r.
    Integer edge_factor = 1, mass_factor = 1;
    int algorithm, starts, iterations, initial_seed;

    static Level collapse(const Level& level, const Clustering& clusters) {
        Level next(clusters.count);
        std::vector<Labels> members(clusters.count);
        for (int u = 0; u < level.size(); ++u) members[clusters.id[u]].push_back(u);
        std::vector<Weight> sums(clusters.count);
        Labels neighbors;
        for (int c = 0; c < clusters.count; ++c) {
            if ((c & 255) == 0) poll_path_interrupt();
            for (int u : members[c]) {
                next.mass[c] += level.mass[u];
                for (const auto& edge : level.adj[u]) {
                    const int d = clusters.id[edge.neighbor];
                    if (d == c) continue; // self links are constant in move comparisons
                    if (sums[d] == 0) neighbors.push_back(d);
                    sums[d] += edge.weight;
                }
            }
            // Seurat's reduced adjacency is in encounter order, not cluster ID order.
            for (int d : neighbors) {
                next.adj[c].push_back({d, std::move(sums[d])});
                sums[d] = 0;
            }
            neighbors.clear();
        }
        return next;
    }

    bool local_move(const Level& level, Clustering& clusters, JavaRandom& rng, Trace& trace) const {
        const int n = level.size();
        if (n == 1) return false;
        std::vector<Weight> mass(n), links(n);
        Labels population(n), unused, candidates;
        for (int u = 0; u < n; ++u) {
            ++population[clusters.id[u]];
            mass[clusters.id[u]] += level.mass[u];
        }
        for (int c = 0; c < n; ++c) if (population[c] == 0) unused.push_back(c);
        const Labels order = rng.permutation(n);
        const RowScale scale(trace,edge_factor,mass_factor,std::is_same_v<Weight,std::uint64_t>);
        int stable = 0, pos = 0;
        bool changed = false;
        do {
            if ((pos & 255) == 0) poll_path_interrupt();
            const int u = order[pos], from = clusters.id[u];
            for (const Arc& edge : level.adj[u]) {
                const int c = clusters.id[edge.neighbor];
                if (links[c] == 0) candidates.push_back(c);
                links[c] += edge.weight;
            }
            mass[from] -= level.mass[u];
            if (--population[from] == 0) unused.push_back(from);
            // The synthetic zero line has ID -1 and wins all exact zero ties.
            // At a right limit, equal values are ordered by slope, then by ID.
            int best = scale.winner(candidates,links,mass,level.mass[u],trace);
            if (trace.right && best >= 0) {
                // Only a line with a smaller opposing mass can overtake.
                // Common row factors cancel when comparing its crossings.
                Weight gap = links[best], volume = mass[best]; // rival zero
                for (int c : candidates) if (mass[c] < mass[best]) {
                    const Weight dv = mass[best] - mass[c];
                    const Weight dw = links[best] - links[c];
#if defined(__SIZEOF_INT128__)
                    if constexpr (std::is_same_v<Weight,std::uint64_t>) {
                        using Wide = unsigned __int128;
                        if (Wide(dw)*volume < Wide(gap)*dv) { gap = dw; volume = dv; }
                    } else
#endif
                    if (Integer(dw) * volume < Integer(gap) * dv) { gap = dw; volume = dv; }
                }
                if (volume > 0) trace.bound(gap * edge_factor, Integer(volume) * level.mass[u] * mass_factor);
            }
            for (int c : candidates) links[c] = 0;
            candidates.clear();
            if (best == -1) {
                // The zero baseline wins every tie with zero. A singleton
                // emptied on this visit is on top of the unused-cluster stack.
                best = unused.back();
                unused.pop_back();
            }
            mass[best] += level.mass[u];
            ++population[best];
            if (best == from) {
                ++stable;
            } else {
                clusters.id[u] = best;
                stable = 1;
                changed = true;
            }
            pos = (pos + 1 == n) ? 0 : pos + 1;
        } while (stable < n);

        Labels compact(n);
        clusters.count = 0;
        for (int c = 0; c < n; ++c) if (population[c]) compact[c] = clusters.count++;
        for (int& c : clusters.id) c = compact[c];
        return changed;
    }

    bool louvain(const Level& level, Clustering& clusters, JavaRandom& rng, Trace& trace) const {
        if (level.size() == 1) return false;
        bool changed = local_move(level, clusters, rng, trace);
        if (clusters.count < level.size()) {
            Level coarse = collapse(level, clusters);
            Clustering higher(coarse.size());
            if (louvain(coarse, higher, rng, trace)) {
                for (int& c : clusters.id) c = higher.id[c];
                clusters.count = higher.count;
                changed = true;
                if (algorithm == 2) local_move(level, clusters, rng, trace);
            }
        }
        return changed;
    }

    // Entry-local resume data are separate from the graph cache. An original
    // partition key includes every numbered label in vertex order.
    struct Reduced {
        Labels key;
        std::optional<Level> graph;
    };

    static void compact_ids(Clustering& p,const Labels& pop) {
        Labels ids(pop.size());
        p.count=0;
        for (int c=0;c<static_cast<int>(pop.size());++c) if (pop[c]) ids[c]=p.count++;
        for (int& c:p.id) c=ids[c];
    }

    bool move_fast(const Level& level, Clustering& clusters, JavaRandom& rng, Trace& trace,
                   Continuation& w, bool coarse) const {
        const int n=level.size();
        if (n==1) return false;
        const Labels order=rng.permutation(n); // includes replayed calls and coarse stops
        auto& stats=w.stats;
        if (w.resume && w.frame<w.resume->frame) {
            const auto& frame=w.tape->frames[w.frame];
            std::size_t first=w.begin();
            for (std::size_t i=first;i<frame.end;++i) {
                const auto& x=w.tape->moves[i];
                clusters.id[x.u]=x.to;
            }
            Labels pop(n);
            for (int c:clusters.id) ++pop[c];
            compact_ids(clusters,pop);
            stats.replay_moves+=frame.end-first;
            stats.prefix_visits+=frame.visits;
            ++w.frame;
            return frame.end!=first;
        }
        const bool resuming=w.resume && w.frame==w.resume->frame;
        const RowScale scale(trace,edge_factor,mass_factor,std::is_same_v<Weight,std::uint64_t>);
        if (coarse && !resuming) {
            // Coarse calls always enter with singleton supernodes.
            bool stop=true;
#if defined(__SIZEOF_INT128__)
            if constexpr (std::is_same_v<Weight,std::uint64_t>) {
                for (int u=0;u<n && stop;++u)
                    stop=scale.no_positive_arc(u,level.adj[u],level.mass);
            } else
#endif
            {
                const Integer cost=mass_factor*trace.numerator_at_start();
                const Integer links=edge_factor*trace.denominator_at_start();
                for (int u=0;u<n && stop;++u) {
                    for (const auto& a:level.adj[u]) if (a.neighbor>u &&
                            links*a.weight>cost*level.mass[u]*level.mass[a.neighbor]) {
                        stop=false;
                        break;
                    }
                }
            }
            if (stop) {
                ++stats.coarse_stops;
                w.finish(n);
                return false;
            }
        }
        std::vector<Weight> mass(n),links(n);
        Labels population(n),unused,candidates;
        for (int u=0;u<n;++u) {
            ++population[clusters.id[u]];
            mass[clusters.id[u]]+=level.mass[u];
        }
        unused.reserve(n);
        for (int c=0;c<n;++c) if (!population[c]) unused.push_back(c);
        int stable=0,pos=0;
        bool changed=false;
        std::uint64_t visits=0;
        if (resuming) {
            const auto& k=*w.resume;
            std::size_t first=w.begin();
            for (std::size_t i=first;i<k.offset;++i) {
                const auto& x=w.tape->moves[i];
                const int a=clusters.id[x.u];
                if (--population[a]==0) unused.push_back(a);
                if (population[x.to]==0) {
                    if (unused.empty() || unused.back()!=x.to) throw std::logic_error("Invalid Seurat move stack");
                    unused.pop_back();
                }
                ++population[x.to];
                mass[a]-=level.mass[x.u];
                mass[x.to]+=level.mass[x.u];
                clusters.id[x.u]=x.to;
            }
            pos=k.pos; stable=k.stable; visits=k.visits;
            changed=k.offset!=first;
            stats.prefix_visits+=visits;
            stats.replay_moves+=k.offset-first;
        }
        constexpr bool small=std::is_same_v<Weight,std::uint64_t>;
#if defined(__SIZEOF_INT128__)
        const bool certify=small && n>=32;
#else
        const bool certify=false;
#endif
        std::vector<std::uint64_t> reserve(certify?n:0);
        do {
            if ((pos&255)==0) poll_path_interrupt();
            if (certify && reserve[order[pos]]) {
                const int begin=pos;
                const int count=std::min({n-stable,n-pos,1024});
                do { ++pos; } while (pos<begin+count && reserve[order[pos]]);
                stable+=pos-begin;
                visits+=pos-begin;
                stats.stable_skips+=pos-begin;
                ++stats.skip_runs;
                if (pos==n) pos=0;
                if (pos-begin>=256) poll_path_interrupt();
                continue;
            }
            const int u=order[pos],from=clusters.id[u];
            ++stats.evaluated;
            stats.arc_reads+=level.adj[u].size();
            for (const auto& edge:level.adj[u]) {
                const int c=clusters.id[edge.neighbor];
                if (links[c]==0) candidates.push_back(c);
                links[c]+=edge.weight;
            }
            mass[from]-=level.mass[u];
            if (--population[from]==0) unused.push_back(from);
            int best=-1;
#if defined(__SIZEOF_INT128__)
            if constexpr (small) {
                if (certify && w.price<Continuation::scale) {
                    std::uint64_t top=0,second=0;
                    int leader=-1;
                    for (int c:candidates) {
                        const auto x=links[c];
                        if (x>top) {second=top;top=x;leader=c;}
                        else if (x>second) second=x;
                    }
                    const auto penalty=static_cast<std::uint64_t>(
                        (static_cast<unsigned __int128>(level.mass[u])*w.price)>>32);
                    // All opposing lines, including zero and as yet unseen
                    // labels, are bounded by the second link sum.
                    if (top-second>penalty) {
                        best=leader;
                        reserve[u]=top-second-penalty;
                    }
                }
            }
#endif
            if (best<0) {
                const bool matched=!trace.differs_at_start;
                best=scale.winner(candidates,links,mass,level.mass[u],trace);
                if (w.writing && matched && trace.differs_at_start)
                    w.tape->point=w.cursor(pos,stable,visits);
                if (trace.right && best>=0) {
                    Weight gap=links[best],volume=mass[best];
                    bool closed=false; // the empty option wins zero ties
                    for (int c:candidates) if (mass[c]<mass[best]) {
                        const Weight dv=mass[best]-mass[c],dw=links[best]-links[c];
                        int cmp;
#if defined(__SIZEOF_INT128__)
                        if constexpr (small) {
                            using Wide=unsigned __int128;
                            const Wide a=Wide(dw)*volume,b=Wide(gap)*dv;
                            cmp=(a>b)-(a<b);
                        } else
#endif
                        { cmp=Integer(Integer(dw)*volume).compare(Integer(gap)*dv); }
                        if (cmp<0) {gap=dw;volume=dv;closed=best<c;}
                        else if (cmp==0) closed=closed && best<c;
                    }
                    if (volume>0) {
                        const Integer top=gap*edge_factor,bot=Integer(volume)*level.mass[u]*mass_factor;
                        const int cmp=trace.order_bound(top,bot);
                        if (cmp<0) {
                            if (w.writing) w.record(top,bot,pos,stable,visits);
                            w.end_closed=closed;
                            if constexpr (small) w.set_price(top,bot,penalty_factor);
                        } else if (cmp==0) w.end_closed=w.end_closed && closed;
                    }
                }
            }
            for (int c:candidates) links[c]=0;
            candidates.clear();
            if (best<0) {best=unused.back();unused.pop_back();}
            mass[best]+=level.mass[u];
            ++population[best];
            if (best==from) ++stable;
            else {
                if (w.writing) w.move(u,best);
                ++stats.moves;
                clusters.id[u]=best;
                stable=1;
                changed=true;
                // Price can only decrease during this trace. Before it
                // first drops below scale there are no reserves to debit.
                if constexpr (small) if (certify && w.price<Continuation::scale) {
                    // A moved neighbor can help, cost one edge weight, or
                    // cost twice that weight. No notification for remote mass
                    // changes is needed because penalty already used all mass.
                    for (const auto& a:level.adj[u]) {
                        auto& left=reserve[a.neighbor];
                        if (left && clusters.id[a.neighbor]!=best) {
                            const auto loss=a.weight*(1+(clusters.id[a.neighbor]==from));
                            left=left>loss?left-loss:0;
                            ++stats.notices;
                        }
                    }
                }
            }
            ++visits;
            pos=pos+1==n?0:pos+1;
        } while (stable<n);
        compact_ids(clusters,population);
        w.finish(visits);
        return changed;
    }

    bool tree_fast(const Level& level,Clustering& p,JavaRandom& rng,Trace& trace,
                   Continuation& w,Reduced& memo) const {
        if (level.size()==1) return false;
        bool changed=move_fast(level,p,rng,trace,w,&level!=&original);
        if (p.count<level.size()) {
            const Level* child=nullptr;
            std::optional<Level> temp;
            if (&level==&original && p.count<=level.size()/2 && p.count<=8192) {
                if (memo.graph && memo.key==p.id) ++w.stats.graph_hits;
                else {
                    memo.key=p.id;
                    memo.graph.reset();
                    memo.graph.emplace(collapse(level,p));
                    ++w.stats.contractions;
                }
                child=&*memo.graph;
            } else {
                temp.emplace(collapse(level,p));
                child=&*temp;
                ++w.stats.contractions;
            }
            Clustering higher(child->size());
            if (tree_fast(*child,higher,rng,trace,w,memo)) {
                for (int& c:p.id) c=higher.id[c];
                p.count=higher.count;
                changed=true;
                if (algorithm==2) move_fast(level,p,rng,trace,w,false);
            }
        }
        return changed;
    }

    Score score(const Clustering& p, bool fast) const {
        // The sum of all internal directed arc weights is bounded by T.
        // In the compact encoding T < 2^63. Keep only the final products
        // and the sum of squared masses in arbitrary precision.
        if constexpr (std::is_same_v<Weight,std::uint64_t>) if (fast) {
            Weight total=0;
            std::vector<Weight> masses(p.count);
            for (int u=0;u<original.size();++u) {
                if ((u&255)==0) poll_path_interrupt();
                const int id=p.id[u];
                masses[id]+=original.mass[u];
                for (const auto& a:original.adj[u])
                    if (id==p.id[a.neighbor]) total+=a.weight;
            }
            Integer squares=0;
            for (auto x:masses) squares+=Integer(x)*x;
            return {Integer(total)*edge_factor,squares*mass_factor};
        }
        Integer within = 0, squares = 0;
        std::vector<Integer> mass(p.count);
        for (int u = 0; u < original.size(); ++u) {
            if ((u & 255) == 0) poll_path_interrupt();
            mass[p.id[u]] += original.mass[u];
            for (const auto& edge : original.adj[u])
                if (p.id[u] == p.id[edge.neighbor]) within += edge.weight;
        }
        for (const auto& x : mass) squares += x * x;
        return {within * edge_factor, squares * mass_factor};
    }

    static Labels order_by_size(Clustering& p) {
        Labels size(p.count), order(p.count), ids(p.count);
        for (int c : p.id) ++size[c];
        std::iota(order.begin(), order.end(), 0);
        std::stable_sort(order.begin(), order.end(), [&](int a, int b) { return size[a] > size[b]; });
        for (int i = 0; i < p.count; ++i) ids[order[i]] = i;
        for (int& c : p.id) c = ids[c];
        return std::move(p.id);
    }

public:
    LouvainOptimizer(int n, const std::vector<Edge>& edges, const Integer& unit, int algorithm,
              int modularity_fxn, int n_start, int n_iter, int random_seed)
        : original(n), algorithm(algorithm), starts(n_start), iterations(n_iter), initial_seed(random_seed) {
        if (n < 1 || starts < 1 || iterations < 1 || unit <= 0 ||
            (algorithm != 1 && algorithm != 2) || (modularity_fxn != 1 && modularity_fxn != 2))
            throw std::invalid_argument("Invalid Seurat Louvain optimizer configuration.");
        Integer total = 0;
        for (const auto& e : edges) {
            if (e.u < 0 || e.v >= n || e.u >= e.v || e.w <= 0)
                throw std::invalid_argument("Seurat optimizer requires positive undirected edges.");
            const Weight w = static_cast<Weight>(e.w);
            original.adj[e.u].push_back({e.v, w});
            original.adj[e.v].push_back({e.u, w});
            original.mass[e.u] += w;
            original.mass[e.v] += w;
            total += 2 * e.w;
        }
        if (modularity_fxn == 1) {
            edge_factor = std::move(total);
        } else {
            std::fill(original.mass.begin(), original.mass.end(), Weight(1));
            mass_factor = unit;
            penalty_factor = unit*n;
        }
    }

    StartResult run_start(JavaRandom rng, Trace& trace, int cap, bool merge, Continuation& w, Reduced& memo) const {
        Clustering p(original.size());
        if (w.fast && std::is_same_v<Weight,std::uint64_t>) w.init_price(trace,penalty_factor);
        for (int i = 0; i < iterations; ++i) {
            poll_path_interrupt();
            if (w.fast) {
                if (!tree_fast(original,p,rng,trace,w,memo)) break;
            } else if (!louvain(original,p,rng,trace)) break;
        }
        auto quality = score(p,w.fast);
        bool eligible = true;
        if (cap && p.count > cap) {
            Labels sizes(p.count);
            for (int id : p.id) ++sizes[id];
            int singles = std::count(sizes.begin(),sizes.end(),1);
            eligible = final_count(original.size(),p.count,singles,merge) <= cap;
        }
        return {std::move(p), std::move(quality), rng, eligible};
    }

    // Each independently scheduled resolution interval owns this cache.
    // A slot represents a complete multilevel start from singleton labels,
    // including the exact Java RNG states before and after that start.
    class Runner {
        const LouvainOptimizer& opt;
        const int cap;
        const bool merge, fast;
        Reduced memo;
        struct Exact {
            std::uint64_t seed;
            Rational point;
            StartResult result;
        };
        struct Entry {
            std::uint64_t seed;
            Rational lo;
            std::optional<Rational> hi;
            bool open_left;
            StartResult result;
            Tape tape;
            bool end_closed;
            std::optional<Exact> previous;
            bool covers(const Trace& t, std::uint64_t state) const {
                return seed == state && (t.start > lo || (t.start == lo && (t.right || !open_left)))
                     && (!hi || t.start < *hi);
            }
        };
        std::vector<std::optional<Entry>> cache;
    public:
        std::uint64_t excluded_traces=0;
        ReuseStats stats;
        explicit Runner(const LouvainOptimizer& o, int cap=0, bool merge=true, bool fast=true)
            : opt(o), cap(cap), merge(merge),fast(fast),
            cache(std::min<std::size_t>(o.starts, 2000000U / static_cast<unsigned>(o.original.size()))) {}
        Labels run(Trace& all) {
            JavaRandom rng(opt.initial_seed);
            Clustering winner(opt.original.size());
            Score best;
            bool any_eligible=false, winner_eligible=false;
            Trace scores(all.start,all.right);
            for (int s = 0; s < opt.starts; ++s) {
                poll_path_interrupt();
                auto* slot = static_cast<std::size_t>(s) < cache.size() ? &cache[s] : nullptr;
                std::optional<StartResult> fresh;
                Entry* old=slot && *slot ? &**slot : nullptr;
                const bool exact=fast && old && !all.right && old->previous &&
                    old->previous->seed==rng.state() && old->previous->point==all.start;
                if (exact) ++stats.closed_hits;
                else if (old && old->covers(all,rng.state())) ++stats.hits;
                else {
                    Trace local(all.start, all.right);
                    const bool same=fast && old && old->seed==rng.state() && old->tape.valid;
                    const bool advance=same && all.right && old->hi && all.start==*old->hi &&
                            !old->tape.records.empty();
                    const bool point=same && !all.right && all.start==old->lo && old->tape.point;
                    Tape next;
                    if (advance) next=std::move(old->tape);
                    Tape* tape=point ? &old->tape : fast && all.right && slot ? &next : nullptr;
                    Continuation w(stats,fast,tape,local,opt.original.size(),advance || point);
                    fresh.emplace(opt.run_start(rng, local, cap, merge, w, memo));
                    if (all.right && slot) {
                        std::optional<Exact> previous;
                        if (fast && old && old->end_closed && old->hi && all.start==*old->hi)
                            previous.emplace(Exact{old->seed,all.start,std::move(old->result)});
                        slot->emplace(Entry{rng.state(),all.start,local.next(),local.differs_at_start,
                            std::move(*fresh),std::move(next),w.end_closed,std::move(previous)});
                        fresh.reset();
                    } else if (all.right) {
                        all.differs_at_start |= local.differs_at_start;
                        if (auto hi = local.next()) all.bound(numerator(*hi),denominator(*hi));
                    }
                }
                if (!fresh && all.right) {
                    const Entry& e = **slot;
                    all.differs_at_start |= e.lo == all.start && e.open_left;
                    if (e.hi) all.bound(numerator(*e.hi),denominator(*e.hi));
                }
                const StartResult& r = exact ? (*slot)->previous->result : fresh ? *fresh : (*slot)->result;
                rng = r.after;
                any_eligible |= r.eligible;
                // Compare at every trace. Start winners may cross while every start is cached.
                if (s == 0 || scores.compare(r.score.observed - best.observed,best.penalty - r.score.penalty) > 0) {
                    best = r.score;
                    winner_eligible=r.eligible;
                    if (winner_eligible) winner = r.partition;
                }
            }
            // When every start fails the cap, no switch between these
            // scores can produce an eligible winner. Keep all move bounds.
            if (any_eligible && all.right) {
                all.differs_at_start |= scores.differs_at_start;
                if (auto end=scores.next()) all.bound(numerator(*end),denominator(*end));
            }
            if (!winner_eligible) {
                ++excluded_traces;
                return Labels(opt.original.size(),-1);
            }
            return order_by_size(winner);
        }
    };
    Labels run(Trace& trace) const { return Runner(*this).run(trace); }
};

using Optimizer = LouvainOptimizer<Integer>;
using CompactOptimizer = LouvainOptimizer<std::uint64_t>;
} // namespace mml_s55
#endif

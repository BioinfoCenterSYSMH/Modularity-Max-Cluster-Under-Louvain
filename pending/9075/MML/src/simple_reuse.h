#ifndef MML_SIMPLE_REUSE_H
#define MML_SIMPLE_REUSE_H
#include "simple_width.h"
#include "pending_row.h"
#include "row_slab.h"

// Each instance belongs to a single graph level and a single evolving state.
// A fork can start with an empty cache; the first visit reconstructs its row.
struct SimpleVisitCertificate {
    int winner = 0;
    bool point_matches = true;
    Integer num = 0, den = 0;
    bool closed = true;

    void constrain(const Integer& a, const Integer& b, bool wins_tie) {
        const int order = den == 0 ? -1 : Integer(a * den).compare(Integer(num * b));
        if (order < 0) {
            num = a;
            den = b;
            closed = wins_tie;
        } else if (order == 0) {
            closed = closed && wins_tie;
        }
    }
};

template<class Weight>
class SimpleMoveCacheT {
    struct Delta {
        int from, to;
        Weight weight;
    };
    struct Crossing {
        int source = -1, a = -1, b = -1;
        std::uint64_t a_epoch = 0, b_epoch = 0;
        Rational r;
    };
    struct Row {
        std::vector<std::pair<int, Weight>> sums;
        std::vector<Delta> pending;
        std::vector<std::uint64_t> decision_epochs;
        std::unique_ptr<SimpleVisitCertificate> decision;
        std::unique_ptr<Crossing> crossing;
        std::uint64_t certified_domain = 0, certified_at = 0;
        int domain_target = -1;
        int decision_source = -1;
        int sums_source = -1;
        bool ready = false;
    };
    MMLRowSlab<Row> rows;
    // Only a row with up-to-date sums can consume a reverse edit. The slab owns
    // every Row; references remain valid when further rows are allocated.
    std::vector<Row*> live_rows;
    std::vector<std::uint64_t> epochs;
    std::uint64_t edit_clock = 0, domain = 1;

public:
    explicit SimpleMoveCacheT(std::size_t n = 0, bool defer = false) : rows(n), epochs(n) {
        // An unavailable optional index leaves the original eager traversal active.
        if(defer)try{live_rows.resize(n,nullptr);}catch(const std::bad_alloc&){}
    }
    static bool defer_enabled(){
        static const bool go=[](){const char* f=std::getenv("MML_DISABLE_DEFERRED_REVERSE");
            return !(f && f[0]=='1' && !f[1]);}();
        return go;
    }

    template<class Bytes> void charge_skeleton(Bytes& bytes) const {
        rows.charge(bytes); bytes.array(live_rows);
        bytes.array(epochs);
    }
    template<class Credit> bool reserve_join_row(int u, std::size_t neighbors, Credit& credit) {
        const auto edits = std::min<std::size_t>(32, neighbors / 2);
        const auto new_sums = neighbors > rows[u].sums.capacity() ? neighbors : 0;
        const auto new_edits = edits > rows[u].pending.capacity() ? edits : 0;
        if (!new_sums && !new_edits) return true;
        if (!credit.reserve(new_sums, sizeof(std::pair<int,Weight>), new_edits, sizeof(Delta))) return false;
        rows[u].sums.reserve(neighbors);
        rows[u].pending.reserve(edits);
        return true;
    }
    // Final-sweep rows may still use the old community slot numbering.
    // A pending neighbor edit means the caller must rebuild from adjacency.
    const std::vector<std::pair<int, Weight>>* clean_sums(int u) const {
        const Row* p=rows.find(u); if(!p) return nullptr;
        const Row& row=*p;
        return row.ready && row.pending.empty() ? &row.sums : nullptr;
    }

    // Only the endpoint reader consumes journals. Contraction and other cache
    // clients keep their existing read-only clean_sums() semantics.
    const std::vector<std::pair<int,Weight>>* endpoint_sums(int u, int source, PendingRowScratch<Weight>& scratch) {
        Row* p=rows.find(u); if(!p || !p->ready) return nullptr;
        Row& row=*p;
        if (row.pending.empty()) return &row.sums;
        if (row.pending.size() > scratch.fresh.size()) return nullptr;
        const auto old_size = row.sums.size();
        const auto added = update_pending_row(row.sums,source,row.pending,scratch,rows.size());
        if (auto* obs = mml_eng::current) {
            ++obs->words[mml_eng::pending_rows];
            obs->words[mml_eng::pending_edits] += row.pending.size();
            obs->words[mml_eng::pending_old_groups] += old_size;
            obs->words[mml_eng::pending_new_slots] += added;
        }
        row.pending.clear();
        row.sums_source = source;
        return &row.sums;
    }

    // Rebuilt rows put the then-current source first if its inside weight
    // is positive. Its absence is also known if the source has not changed.
    // After the node itself moves, its new source can be anywhere in sums.
    int clean_source_position(int u, int source) const {
        const Row* p=rows.find(u); if(!p) return -1;
        const Row& row=*p;
        if (!row.sums.empty() && row.sums.front().first == source) return 0;
        if (row.sums_source != source) {
            for (std::size_t i=1; i<row.sums.size(); ++i)
                if (row.sums[i].first == source) return static_cast<int>(i);
        }
        return -1;
    }

    template<class Graph>
    void collect(const Graph& graph, int u, const Labels& group, int source,
                 Labels& targets, std::vector<Weight>& links, std::vector<bool>& active) {
        Row& row = rows[u];
        targets.clear();
        targets.push_back(source);
        active[source] = true;
        const auto add_target = [&](int c) {
            if (!active[c]) {
                active[c] = true;
                targets.push_back(c);
            }
        };

        if (!row.ready) {
            auto accumulate = [&](int v, const auto& weight) {
                const int c = group[v];
                add_target(c);
                using EdgeWeight = std::decay_t<decltype(weight)>;
                if constexpr (std::is_same_v<Weight, Branch128> && std::is_same_v<EdgeWeight, std::uint64_t>)
                    links[c] = static_cast<std::uint64_t>(links[c]) + weight; // row sum proved to fit
                else links[c] += weight;
            };
            if constexpr (std::is_same_v<Weight, Branch128>) {
                graph.candidate_edges(u, accumulate);
            } else {
                for (const auto& [v, weight] : graph.adjacency[u]) accumulate(v, weight);
            }
        } else {
            for (const auto& [c, weight] : row.sums) {
                add_target(c);
                links[c] = weight;
            }
            if (row.pending.empty()) return;
            for (const auto& delta : row.pending) {
                add_target(delta.to);
                links[delta.from] -= delta.weight;
                links[delta.to] += delta.weight;
            }
        }

        // Retain only positive neighbor sums. The source is a candidate even
        // when there are no neighbors in it.
        row.sums.clear();
        std::size_t keep = 0;
        for (int c : targets) {
            if (links[c] != 0) row.sums.emplace_back(c, links[c]);
            if (c == source || links[c] != 0) targets[keep++] = c;
            else active[c] = false;
        }
        targets.resize(keep);
        row.pending.clear();
        row.sums_source = source;
        row.ready = true;
        if (!live_rows.empty()) live_rows[u]=&row;
    }

    template<class Graph>
    void moved(const Graph& graph, int u, int from, int to) {
        moved(graph, u, from, to, [](int, const Weight&) {});
    }

    template<class Graph, class UpdateNeighbour>
    void moved(const Graph& graph, int u, int from, int to, UpdateNeighbour update) {
        if (from == to) return;
        if (edit_clock == std::numeric_limits<std::uint64_t>::max()) {
            rows.each([](Row& row) {
                row.decision_source = -1;
                row.crossing.reset();
            });
            std::fill(epochs.begin(), epochs.end(), 0);
            edit_clock = 0;
        }
        epochs[from] = epochs[to] = ++edit_clock;
        if constexpr (std::is_same_v<Weight,Branch128>) {
            if (!live_rows.empty()) {
                const auto& graph_row=graph.compact->rows[u];
                graph.compact->reverse->deferred(u,graph_row,graph.compact->weights,
                    [&](int v,const Weight& raw,const auto& lookup) {
                        // This update is in original graph units, even on cold rows.
                        update(v,raw);
                        auto* p=live_rows[v];if(!p)return;
                        p->decision_source=-1;
                        // The capped edit limit is always <=32. Saturated rows
                        // are invalidated without reading their reverse palette.
                        if(p->pending.size()<32 && lookup([&](const auto& w,std::size_t cap){
                            if(p->pending.size()>=cap)return false;
                            p->pending.push_back({from,to,Weight(w)}); return true;
                        })) return;
                        p->ready=false;p->pending.clear();live_rows[v]=nullptr;
                    });
                return;
            }
        }
        auto edit = [&](int v, const Weight& weight, const auto& reverse_weight, std::size_t neighbors) {
            update(v, weight); // inside[] and contraction always use common units
            Row* p=rows.find(v); if(!p || !p->ready) return;
            Row& row=*p;
            row.decision_source = -1;
            // When many neighboring cells have moved, rebuilding the row from
            // its edges costs less than recording an arbitrarily long journal.
            if (row.pending.size() >= std::min<std::size_t>(32, neighbors / 2)) {
                row.ready = false;
                row.pending.clear();
            } else {
                row.pending.push_back({from, to, Weight(reverse_weight)});
            }
        };
        if constexpr (std::is_same_v<Weight, Branch128>) {
            graph.edited_neighbors(u, edit);
        } else {
            for (const auto& [v, weight] : graph.adjacency[u])
                edit(v, weight, weight, graph.adjacency[v].size());
        }
    }

    // A branch state keeps its interval until its first diverging decision.
    // Its left child narrows that interval. Siblings and contracted levels
    // start with entirely fresh caches. Mark the change once for the whole
    // state, without storing a pair of shared resolution references per row.
    // Every point and its tie owner in a child belongs to the parent.
    // Incidence, source and candidate-volume epoch checks still apply.
    void narrow_domain() const noexcept {}
    // Called only on the union of two previously separate lanes.
    void new_domain() {
        if (++domain == 0) {
            rows.each([](Row& row){row.certified_domain=0;});
            domain = 1;
        }
    }

    // The previous visit proved the same winner on both ends of this domain.
    // A neighbor move clears decision_source, including when a new candidate
    // would enter the row. Other moves can only affect candidate volumes;
    // their last-edit stamps must precede the saved decision.
    bool domain_winner(int u, int source, int& winner) const {
        const Row* p=rows.find(u); if(!p) return false;
        const Row& row=*p;
        if (row.certified_domain != domain || row.decision_source != source) return false;
        if (row.certified_at != edit_clock) {
            if (epochs[source] > row.certified_at) return false;
            for (const auto& entry : row.sums) {
                if (epochs[entry.first] > row.certified_at) return false;
            }
        }
        winner = row.domain_target;
        return true;
    }

    void remember_domain(int u, int source, int winner) {
        Row& row = rows[u];
        row.certified_domain = domain;
        row.certified_at = edit_clock;
        row.decision_source = source;
        row.domain_target = winner;
    }

    // Branch engine: a crossing only depends on the queried vertex, its
    // source and the two groups. Membership changes increment group epochs
    // even if the two groups later recover their old total weights.
    template<class Compute>
    const Rational& cached_intersection(int u, int source, int a, int b, Compute compute) {
        if (b < a) std::swap(a, b);
        auto& slot = rows[u].crossing;
        if (!slot) slot = std::make_unique<Crossing>();
        if (slot->source != source || slot->a != a || slot->b != b ||
            slot->a_epoch != epochs[a] || slot->b_epoch != epochs[b]) {
            slot->r = compute();
            slot->source = source;
            slot->a = a;
            slot->b = b;
            slot->a_epoch = epochs[a];
            slot->b_epoch = epochs[b];
        }
        return slot->r;
    }

    // Legacy runs use a single resolution and side for the cache lifetime.
    // Unchanged incident memberships and group volumes preserve all candidate
    // lines, their winner at the endpoint, and their earliest future crossing.
    const SimpleVisitCertificate* decision(int u, int source, const Labels& targets) const {
        const Row* p=rows.find(u); if(!p) return nullptr;
        const Row& row=*p;
        if (row.decision_source != source || row.decision_epochs.size() != targets.size())
            return nullptr;
        for (std::size_t i = 0; i < targets.size(); ++i) {
            if (row.decision_epochs[i] != epochs[targets[i]]) return nullptr;
        }
        return row.decision.get();
    }

    void remember(int u, int source, const Labels& targets, SimpleVisitCertificate result) {
        Row& row = rows[u];
        row.decision_source = source;
        row.decision_epochs.resize(targets.size());
        for (std::size_t i = 0; i < targets.size(); ++i)
            row.decision_epochs[i] = epochs[targets[i]];
        if (!row.decision) row.decision = std::make_unique<SimpleVisitCertificate>();
        *row.decision = std::move(result);
    }
};
using SimpleMoveCache = SimpleMoveCacheT<Integer>;

template<class TraceType>
int simple_cached_choice(SimpleMoveCache& cache, int u, int source, const Labels& targets,
                         const std::vector<Integer>& links, const std::vector<Integer>& volume,
                         const Integer& degree, const Integer& scaled_degree, TraceType& trace) {
    const auto apply = [&](const SimpleVisitCertificate& cert) {
        if (trace.right) {
            trace.start_closed = trace.start_closed && cert.point_matches;
            if (cert.den != 0) trace.constrain(cert.num, cert.den, cert.closed);
        }
        return cert.winner;
    };
    if (const auto* saved = cache.decision(u, source, targets)) return apply(*saved);
    int best = source, point_best = source;
    for (int target : targets) {
        if (target == source) continue;
        int at_point;
        const int order = trace.compare(links[target] - links[best], volume[target] - volume[best],
                                        scaled_degree, at_point);
        if (trace.right &&
            (at_point > 0 || (at_point == 0 && point_best != source && target < point_best))) {
            point_best = target;
        }
        if (order > 0 || (order == 0 && best != source && target < best)) best = target;
    }
    SimpleVisitCertificate cert;
    cert.winner = best;
    cert.point_matches = point_best == best;
    if (trace.right) {
        for (int target : targets) {
            if (volume[best] > volume[target]) {
                cert.constrain(links[best] - links[target], degree * (volume[best] - volume[target]),
                               best == source || (target != source && best < target));
            }
        }
    }
    apply(cert);
    cache.remember(u, source, targets, std::move(cert));
    return best;
}
#endif

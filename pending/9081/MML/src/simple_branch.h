#ifndef MML_SIMPLE_BRANCH_H
#define MML_SIMPLE_BRANCH_H
#include "ancestor_budget.h"
#include "portable_stay.h"
#include "skip_block.h"
#include "majority_stay.h"
#include "ordered_mask.h"

// A boundary stores rho = resolution / total weighted degree. Neighbour and
// community weights stay integral, including tests at single-point ties.
struct BranchBound {
    Rational rho;
    Integer num, den;
    double approximate;
    std::string text;
    std::uint64_t floor_resolution;
    unsigned positive_bin = 0;
    std::uint64_t twice_upper = 0, max_penalty_degree = 0;
    bool usable_upper = false;
    Branch128 portable_volume_limit, portable_half_limit;

    BranchBound(Rational value, const Integer& total)
        : rho(std::move(value)), num(numerator(rho)), den(denominator(rho)),
          approximate(std::numeric_limits<double>::quiet_NaN()),
          text() {
        portable_volume_limit=portable_stay::volume_limit(num,den);
        portable_half_limit=portable_volume_limit>>1;
        const Rational resolution = rho * total;
        text = resolution.str();
        const Integer q = numerator(resolution) / denominator(resolution);
        constexpr auto limit = std::numeric_limits<std::uint64_t>::max() - 1;
        floor_resolution = q >= limit ? limit : q.convert_to<std::uint64_t>();
        if (floor_resolution) positive_bin = 1 + boost::multiprecision::msb(Integer(floor_resolution));
        const Integer ceil_resolution = q + (numerator(resolution) % denominator(resolution) != 0);
        if (ceil_resolution <= limit / 2) {
            usable_upper = true;
            twice_upper = 2 * ceil_resolution.convert_to<std::uint64_t>();
            max_penalty_degree = twice_upper ? std::numeric_limits<std::uint64_t>::max() / twice_upper :
                                               std::numeric_limits<std::uint64_t>::max();
        }
        if (num == 0) approximate = 0;
        // The numerator and denominator each convert to a finite normal
        // double; a quotient with a subnormal value disables the filter.
        else if (boost::multiprecision::msb(num) < 1000 && boost::multiprecision::msb(den) < 1000) {
            const double ratio = num.convert_to<double>() / den.convert_to<double>();
            if (std::isnormal(ratio)) approximate = ratio;
        }
    }
};

using BranchEnd = std::shared_ptr<const BranchBound>;

struct BranchRange {
    BranchEnd lo, hi;   // A missing upper end is positive infinity.
    bool lc, rc;
    // Point children and an equal pair of input bounds share the same object.
    bool point() const { return lo == hi; }
};

struct BranchPiece {
    BranchRange range;
    int target;
};

template<class Backend>
auto charge_rational_storage(AncestorBytes& bytes, const Backend& ratio, int)
    -> decltype(ratio.num().capacity(), void()) {
    bytes.allocation(ratio.num().capacity(), sizeof(*ratio.num().limbs()));
    bytes.allocation(ratio.denom().capacity(), sizeof(*ratio.denom().limbs()));
}
template<class Backend>
auto charge_rational_storage(AncestorBytes& bytes, const Backend& ratio, long)
    -> decltype(ratio.data().numerator().backend().capacity(), void()) {
    const auto& num = ratio.data().numerator().backend();
    const auto& den = ratio.data().denominator().backend();
    bytes.allocation(num.capacity(), sizeof(*num.limbs()));
    bytes.allocation(den.capacity(), sizeof(*den.limbs()));
}
inline void charge_endpoint(AncestorBytes& bytes, const BranchEnd& bound) {
    if (!bound) return;
    bytes.allocation(1, sizeof(BranchBound) + 64);
    bytes.allocation(bound->text.capacity(), sizeof(char));
    bytes.allocation(bound->num.backend().capacity(), sizeof(*bound->num.backend().limbs()));
    bytes.allocation(bound->den.backend().capacity(), sizeof(*bound->den.backend().limbs()));
    charge_rational_storage(bytes, bound->rho.backend(), 0);
}

template<class W>
W branch_weight(const Integer& x) {
    if constexpr (std::is_same_v<W, Integer>) return x;
    else return x.template convert_to<W>();
}

template<class W>
double branch_double(const W& x) {
    if constexpr (std::is_same_v<W, Integer>) return x.template convert_to<double>();
    else if constexpr (std::is_same_v<W, Branch128>) return bounded_double(x);
    else return static_cast<double>(x);
}

#include "simple_row_codes.h"
#include "root_contraction_reuse.h"

// Packed adjacency is immutable and shared by sibling states.
template<class W>
struct BranchLevel {
    std::vector<std::vector<std::pair<int, W>>> adjacency;
    std::vector<W> degree;
    std::unique_ptr<CompactWideRoot> compact;
    mutable AncestorLevelCharge ancestor_charge;
    std::size_t reduced_rows = 0;
    std::unique_ptr<root_contraction::Table<W>> root_memo;
    // Marks communities of exactly one previous-level unit, not necessarily
    // one original cell. The mark certifies the stay decision at contraction.
    std::vector<unsigned char> inherited_singleton;

    BranchLevel(const Network& input, ReverseEdgeBudget& table_budget) : adjacency(input.volume.size()) {
        if constexpr (std::is_same_v<W, Branch128>) {
            auto candidate = std::make_unique<CompactWideRoot>(input, table_budget);
            if (!candidate->rows.empty()) {
                reduced_rows = candidate->reduced;
                compact = std::move(candidate);
                const char* disabled=std::getenv("MML_DISABLE_ROOT_CONTRACTION_CACHE");
                if(input.volume.size()>=512 && input.volume.size()<=131072 && !(disabled && *disabled=='1') &&
                   AncestorBudget::configured_limit()>=64u*1024u*1024u)try {root_memo=std::make_unique<root_contraction::Table<W>>();}catch(const std::bad_alloc&){}
            }
        }
        degree.reserve(adjacency.size());
        for (std::size_t u = 0; u < adjacency.size(); ++u) {
            degree.push_back(branch_weight<W>(input.volume[u]));
            if constexpr (std::is_same_v<W, Branch128>) if (compact) continue;
            auto& row = adjacency[u];
            row.reserve(input.adjacency[u].size());
            for (const auto& [v, w] : input.adjacency[u]) row.emplace_back(v, branch_weight<W>(w));
        }
    }

    W move_degree(int u) const {
        if constexpr (std::is_same_v<W, Branch128>)
            if (compact && !compact->rows[u].quotient.empty()) return compact->rows[u].degree;
        return degree[u];
    }
    W common_units(int u, const W& w) const {
        if constexpr (std::is_same_v<W, Branch128>)
            if (compact) return w * compact->rows[u].divisor;
        return w;
    }
    template<class Visit> void raw_edges(int u, std::size_t first, Visit visit) const {
        if constexpr (std::is_same_v<W, Branch128>) {
            if (compact) {
                const auto& row = compact->rows[u];
                for (std::size_t i = first; i < row.codes.size(); ++i)
                    visit(row.neighbors[i], compact->weights[row.codes[i]]);
                return;
            }
        }
        const auto& row = adjacency[u];
        for (std::size_t i = first; i < row.size(); ++i) visit(row[i].first, row[i].second);
    }
    std::size_t upper_offset(int u) const {
        if constexpr (std::is_same_v<W, Branch128>) {
            if (compact) {
                const auto& row = compact->rows[u].neighbors;
                return std::upper_bound(row.begin(), row.end(), u) - row.begin();
            }
        }
        const auto& row = adjacency[u];
        return std::upper_bound(row.begin(), row.end(), u, [](int v, const auto& edge) {
            return v < edge.first;
        }) - row.begin();
    }
    template<class Visit> void candidate_edges(int u, Visit visit) const {
        if (compact) {
            const auto& row = compact->rows[u];
            if (!row.quotient.empty()) {
                for (std::size_t i = 0; i < row.codes.size(); ++i)
                    visit(row.neighbors[i], row.quotient[row.codes[i]]);
                return;
            }
        }
        raw_edges(u, 0, visit);
    }
    template<class Edit> void edited_neighbors(int u, Edit edit) const {
        if (compact) {
            const auto& row = compact->rows[u];
            if (compact->reverse) {
                compact->reverse->edited_neighbors(u, row, compact->weights, edit);
                return;
            }
            for (std::size_t i = 0; i < row.codes.size(); ++i) {
                const auto code = row.codes[i];
                const int v = row.neighbors[i];
                const auto& reverse = compact->rows[v];
                const W& raw = compact->weights[code];
                if (reverse.quotient.empty()) edit(v, raw, raw, reverse.codes.size());
                else edit(v, raw, reverse.quotient[code], reverse.codes.size());
            }
            return;
        }
        for (const auto& [v, raw] : adjacency[u]) edit(v, raw, raw, adjacency[v].size());
    }

    // Copy only the small coarse graph. In a given coarse row the first
    // appearance of destination b comes from its smallest incident unit u in
    // the source group. Clean sums and raw edges have exactly the same set of
    // positive destinations. Different u values therefore have fixed order.
    // Only destinations first seen in the SAME u require reading today's
    // physical neighbor order. The callback reproduces the constructor below.
    struct ReorderTag {};
    BranchLevel(ReorderTag,const BranchLevel& old,const Labels& group,const Labels& ids,
                const SimpleMoveCacheT<W>& cache,const root_contraction::Entry<W>& entry,bool& valid)
        :adjacency(entry.coarse->adjacency.size()),degree(entry.coarse->degree),
         inherited_singleton(entry.coarse->inherited_singleton) {
        valid=false;
        const auto& stored=entry.coarse->adjacency;const auto& order=*entry.order;
        const int n=static_cast<int>(degree.size());
        AncestorBytes footprint(sizeof(BranchLevel)+128);
        footprint.array(adjacency);footprint.array(degree);
        // The ordinary constructor charges the original count-byte flag
        // allocation, even when it subsequently clears the array.
        inherited_singleton.reserve(n);footprint.array(inherited_singleton);
        for(int c=0;c<n;++c){
            std::size_t capacity=stored[c].size();
            if(order.single[c]>=0)if(const auto* clean=cache.clean_sums(order.single[c]))capacity=clean->size();
            adjacency[c].reserve(capacity);
            adjacency[c].assign(stored[c].begin(),stored[c].end());footprint.array(adjacency[c]);
        }
        std::array<int,root_contraction::Table<W>::max_groups> position;
        position.fill(-1);
        for(const auto& b:order.tied){
            const auto& from=stored[b.source];auto& to=adjacency[b.source];int cursor=b.first;
            for(int i=b.first;i<b.end;++i)position[from[i].first]=i;
            bool defined=true;
            auto visit=[&](int c){
                if(c<0 || c>=n){defined=false;return;}
                const int pos=position[c];
                if(pos>=0){to[cursor++]=from[pos];position[c]=-1;}
            };
            if(const auto* clean=cache.clean_sums(b.unit)){
                for(const auto& item:*clean)visit(ids[item.first]);
            } else {
                old.raw_edges(b.unit,0,[&](int v,const W&){visit(group[v]);});
            }
            if(!defined || cursor!=b.end)return; // fall back to the complete constructor
        }
        ancestor_charge.bytes=footprint.value();valid=true;
    }

    std::shared_ptr<BranchLevel> contracted(const Labels& groups,const Labels& ids,int count,
                                           const SimpleMoveCacheT<W>& cache) const {
        if(root_memo && root_contraction::Table<W>::eligible(groups.size(),count))try{
            const auto h=root_memo->hash(groups);
            if(const auto saved=root_memo->get(groups,h)){
                bool valid;
                auto candidate=std::make_shared<BranchLevel>(ReorderTag{},*this,groups,ids,cache,*saved,valid);
                if(valid)return candidate;
            }
            auto layout=std::make_unique<root_contraction::Order>(count);
            auto next=std::make_shared<BranchLevel>(*this,groups,ids,count,cache,layout.get());
            try {root_memo->put(groups,h,next,std::move(layout));}catch(const std::bad_alloc&){}
            return next;
        }catch(const std::bad_alloc&){} // optional allocations may always fall back
        return std::make_shared<BranchLevel>(*this,groups,ids,count,cache);
    }

    // Pack a contracted level directly. Clean cached rows already contain
    // weights to whole old communities: map their slots onto the new IDs.
    // For a merged source, add the rows of its members. Preserve full weighted
    // degrees (including internal edges) but omit internal edges from adjacency.
    BranchLevel(const BranchLevel& old, const Labels& group, const Labels& ids,
                int count, const SimpleMoveCacheT<W>& cache,root_contraction::Order* ordering=nullptr)
        : adjacency(count), degree(count), inherited_singleton(count) {
        Labels first(count, -1), next(group.size());
        for (int u = static_cast<int>(group.size()) - 1; u >= 0; --u) {
            const int c = group[u];
            next[u] = first[c];
            first[c] = u;
            degree[c] += old.degree[u];
        }
        std::vector<W> weights(count);
        Labels targets;
        Labels first_unit(ordering?count:0);
        // Accumulate actual coarse row capacities during construction. The
        // root is already pinned by the plan and carries no optional charge.
        AncestorBytes footprint(sizeof(BranchLevel) + 128);
        footprint.array(adjacency);
        footprint.array(degree);
        footprint.array(inherited_singleton);
        bool any_singleton = false;
        for (int c = 0; c < count; ++c) {
            if ((c & 255) == 0) poll_path_interrupt();
            auto& row = adjacency[c];
            const int u0 = first[c];
            if (next[u0] == -1) {
                inherited_singleton[c] = 1;
                if(ordering)ordering->single[c]=u0;
                any_singleton = true;
                if (const auto* sums = cache.clean_sums(u0)) {
                    row.reserve(sums->size());
                    for (const auto& [slot, w] : *sums) {
                        const int other = ids[slot];
                        if (other != c) row.emplace_back(other, old.common_units(u0, w));
                    }
                    footprint.array(row);
                    if(ordering)ordering->note(c,row,first_unit,u0);
                    continue;
                }
            }
            targets.clear();
            int current_u=-1;
            auto add = [&](int other, const W& w) {
                if (other == c) return;
                if (weights[other] == 0) {targets.push_back(other);if(ordering)first_unit[other]=current_u;}
                weights[other] += w;
            };
            for (int u = u0; u >= 0; u = next[u]) {
                current_u=u;
                if (const auto* sums = cache.clean_sums(u)) {
                    for (const auto& [slot, w] : *sums) add(ids[slot], old.common_units(u, w));
                } else {
                    old.raw_edges(u, 0, [&](int v, const W& w) { add(group[v], w); });
                }
            }
            row.reserve(targets.size());
            for (int other : targets) {
                row.emplace_back(other, weights[other]);
                weights[other] = 0;
            }
            footprint.array(row);
            if(ordering)ordering->note(c,row,first_unit);
        }
        ancestor_charge.bytes = footprint.value();
        if (!any_singleton) inherited_singleton.clear();
    }
};

#include "coarse_stop.h"

template<class W>
struct BranchState {
    std::shared_ptr<const BranchLevel<W>> level;
    // Across node moves, labels is an immutable map from original cells to
    // this graph level. Siblings share it; contraction publishes a new map.
    std::shared_ptr<const Labels> labels;
    Labels group;
    std::vector<W> volume;
    // Only the packed original level uses the multi-cell certificate. Each
    // entry is the current edge sum into this unit's own group, excluding self.
    std::vector<W> inside;
    // Each input edge has one undirected weight. An original self-loop
    // contributes no changing internal edge; the reference ignores diagonals.
    W q_internal = 0;
    BranchProduct<W> q_squares = 0;
    bool q_track = false;
    Integer incremental_numerator(const Integer& total) const {
        return Integer(q_internal) * 2 * total - Integer(q_squares);
    }
    int unit = 0;
    bool changed = false;
    SimpleMoveCacheT<W> cache;
    std::vector<unsigned char> stay_code;
    portable_stay::OrderedStayBlocks<W> stay_blocks;
    portable_stay::OrderedMask<W> ordered_mask;
    void lost_stay(int u) {
        if (stay_code[u]) { ordered_mask.changed(u,stay_code[u],0); stay_code[u]=0; stay_blocks.retest(static_cast<unsigned>(u)); }
    }
    void set_stay(int u,unsigned char c) {
        const auto old=stay_code[u];
        if (old==c) return;
        ordered_mask.changed(u,old,c);
        stay_code[u]=c;
        // A change of provenance alone does not weaken a cached block.
        if (portable_stay::strength(old)!=portable_stay::strength(c))
            stay_blocks.retest(static_cast<unsigned>(u));
    }
    void learn_majority(int u) {
        // Called only by the positive-stay rule at a root with inside[].
        if constexpr (!std::is_same_v<W,Integer>) {
            const auto old=stay_code[u];
            if (old==portable_stay::majority_full) return;
            const auto fresh=portable_stay::from_inside(level->degree[u],inside[u]);
            if (portable_stay::should_install(old,fresh)) {
                set_stay(u,fresh);
#ifdef MML_RESEARCH_COUNTERS
                mml_eng::add(mml_eng::majority_trained);
#endif
            }
        }
    }
    void after_inside_edit(int v,bool own_decreased,bool untouched_own) {
        if constexpr (!std::is_same_v<W,Integer>) {
            const auto old=stay_code[v];
            if (!old) return;
            if (!portable_stay::is_majority(old)) {lost_stay(v); return;}
            if (own_decreased) {
                // Must recheck *after* inside[v] has been updated.
                set_stay(v,portable_stay::from_inside(level->degree[v],inside[v]));
            }
#ifdef MML_RESEARCH_COUNTERS
            if (untouched_own) mml_eng::add(mml_eng::majority_survived_external);
#endif
        }
    }
    bool skip_block(const BranchRange& range) {
        if constexpr (std::is_same_v<W,Integer>) return false;
        else return stay_blocks.skip(static_cast<unsigned>(unit),
            range.hi ? &range.hi->portable_volume_limit : nullptr,
            [&](unsigned u) {return portable_stay::strength(stay_code[u]);},
            [&](unsigned u)->W {return volume[group[u]]-level->degree[u];});
    }
    bool first_inherited_sweep;

    void train_stay(int u,int source) {
        if constexpr (!std::is_same_v<W,Integer>) {
            if (stay_code[u]) return;
            const auto* sums=cache.clean_sums(u);
            if (!sums) return;
            const int pos=cache.clean_source_position(u,source);
            if (pos<0) return;
            const auto& own=(*sums)[pos].second;
            W rival=0;
            for (const auto& x:*sums) if (x.first!=source && x.second>rival) {
                rival=x.second;
                if (rival>=own) return;
            }
            stay_code[u]=portable_stay::encode(level->move_degree(u),own,rival);
            if (stay_code[u]) { ordered_mask.changed(u,0,stay_code[u]); stay_blocks.retest(static_cast<unsigned>(u)); }
#ifdef MML_ENGINEERING_OBSERVER_H
            if (stay_code[u]) mml_eng::add(mml_eng::portable_trained);
#endif
        }
    }


    BranchState(std::shared_ptr<const BranchLevel<W>> g, Labels mapping, bool track_inside = false)
        : BranchState(std::move(g),std::make_shared<const Labels>(std::move(mapping)),track_inside) {}
    BranchState(std::shared_ptr<const BranchLevel<W>> g, std::shared_ptr<const Labels> mapping, bool track_inside = false)
        : level(std::move(g)), labels(std::move(mapping)), group(level->degree.size()), volume(level->degree),
          inside(track_inside ? group.size() : 0), cache(group.size(),level->compact && level->compact->reverse && SimpleMoveCacheT<W>::defer_enabled()), stay_code(std::is_same_v<W,Integer> ? 0 : group.size(), 0), stay_blocks(stay_code.size()), ordered_mask(stay_code.size(),volume), first_inherited_sweep(!level->inherited_singleton.empty()) {
        std::iota(group.begin(), group.end(), 0);
    }
    std::size_t ancestor_bytes(const std::vector<BranchPiece>& pieces) const {
        // The caller drops all row caches before retaining this state. The
        // charge includes the frame, mutable arrays, pieces and their bounds.
        AncestorBytes bytes(4096 + sizeof(BranchState));
        bytes.array(*labels); bytes.array(group); bytes.array(volume); bytes.array(inside); bytes.array(stay_code); stay_blocks.charge(bytes); ordered_mask.charge(bytes);
        bytes.array(pieces);
        for (const auto& piece : pieces) {
            charge_endpoint(bytes, piece.range.lo);
            charge_endpoint(bytes, piece.range.hi);
        }
        return bytes.value();
    }
    // Sibling branches populate their own scratch cache lazily.
    BranchState(const BranchState& s)
        : level(s.level), labels(s.labels), group(s.group), volume(s.volume), inside(s.inside),
          q_internal(s.q_internal), q_squares(s.q_squares), q_track(s.q_track),
          unit(s.unit), changed(s.changed), cache(group.size(),level->compact && level->compact->reverse && SimpleMoveCacheT<W>::defer_enabled()), stay_code(s.stay_code), stay_blocks(s.stay_blocks), ordered_mask(s.ordered_mask), first_inherited_sweep(s.first_inherited_sweep) {}
    BranchState(BranchState&&) = default;
    BranchState& operator=(BranchState&&) = default;

    void apply(int winner) {
        const int source = group[unit];
        if (winner != source) {
            const W& d = level->degree[unit];
            volume[source] -= d;
            // After removing u from A, delta(sum V^2)=2*d*(V_B-V_A_remaining).
            // Magnitudes fit in B^2, with B the global total degree.
            if (q_track) {
                const auto& a=volume[source];
                const auto& b=volume[winner];
                if (a!=b) {
                    const W diff = b>a ? W(b-a) : W(a-b);
                    BranchProduct<W> delta=BranchProduct<W>(d)*diff;
                    delta += delta;
                    if (b>a) q_squares += delta; else q_squares -= delta;
                }
            }
#ifdef MML_RESEARCH_COUNTERS
            mml_eng::add(mml_eng::successful_moves);
#endif
            volume[winner] += d;
            group[unit] = winner;
            changed = true;
            if constexpr (!std::is_same_v<W,Integer>) {lost_stay(unit); stay_blocks.moved(d); ordered_mask.account(volume[winner]);}
            if (inside.empty() && q_track) {
                W leaving=0, entering=0;
                cache.moved(*level,unit,source,winner,[&](int v,const W& w) {
                    if constexpr (!std::is_same_v<W,Integer>) lost_stay(v);
                    if(group[v]==source) leaving+=w;
                    else if(group[v]==winner) entering+=w;
                });
                q_internal-=leaving;
                q_internal+=entering;
            } else if (inside.empty()) {
                if constexpr (std::is_same_v<W,Integer>) cache.moved(*level,unit,source,winner);
                else cache.moved(*level,unit,source,winner,[&](int v,const W&) {lost_stay(v);});
            } else {
                W new_inside = 0;
                cache.moved(*level, unit, source, winner, [&](int v, const W& w) {
                    const bool decreased=group[v]==source, increased=group[v]==winner;
                    if (decreased) inside[v]-=w;
                    if (increased) {
                        inside[v] += w;
                        new_inside += w;
                    }
                    after_inside_edit(v,decreased,!decreased && !increased);
                });
                if(q_track) {q_internal-=inside[unit]; q_internal+=new_inside;}
                inside[unit] = new_inside;
            }
        }
        ++unit;
    }

    // Return true when the current complete sweep terminates this path.
    bool finish_sweep(const BranchRange& range) {
        if (changed) {
            changed = false;
            unit = 0;
            first_inherited_sweep = false;
            return false;
        }
        Labels ids(group.size(), -1);
        int count = 0;
        for (int& id : group) {
            if (ids[id] < 0) ids[id] = count++;
            id = ids[id];
        }
        // With n nonempty groups among n units, canonicalizing by first
        // occurrence makes group[u]==u, even when the old slot IDs differed.
        if (static_cast<std::size_t>(count) == group.size()) return true;
        auto projected = std::make_shared<Labels>();
        projected->reserve(labels->size());
        for (int label : *labels) projected->push_back(group[label]);
        // 'projected' is writable only inside this call. No task may use this
        // state until the call returns; siblings still hold the previous map.
        labels = projected;
        mml_eng::Stage stage(mml_eng::contraction);
        // Zero or one merged unit leaves no uncertified pair. All labels
        // already use the canonical mapping of the final old communities.
        if (count == 1 || group.size() - static_cast<std::size_t>(count) == 1) {
            mml_eng::add(mml_eng::level_trivial);
            return true;
        }
        // For small layers construction is cheap. At r below one, a single
        // large merged group can otherwise dominate the witness search.
        if (group.size() >= 128 && range.lo->floor_resolution >= 1) {
            mml_eng::add(mml_eng::level_prechecks);
            const auto certificate = exact_coarse_stop(*level, group, ids, count, volume, cache, range, *projected);
            if (certificate.outcome == CoarseOutcome::unbounded) mml_eng::add(mml_eng::tiny_unbounded);
            if (certificate.outcome != CoarseOutcome::unbounded && certificate.outcome != CoarseOutcome::stable)
                mml_eng::add(mml_eng::tiny_attempts);
            if (certificate.outcome == CoarseOutcome::size_limit) mml_eng::add(mml_eng::tiny_limit);
            if (certificate.outcome == CoarseOutcome::uncertain) mml_eng::add(mml_eng::tiny_uncertain);
            if (certificate.outcome == CoarseOutcome::solved) {
                // This shortcut can change projected labels without replaying
                // every coarse move. Use the full reference score for this leaf.
                q_track=false;
                mml_eng::add(mml_eng::tiny_certified);
                mml_eng::add(mml_eng::tiny_blocks, certificate.blocks);
                mml_eng::add(mml_eng::tiny_units, certificate.units);
                return true;
            }
            if (certificate.outcome == CoarseOutcome::stable) {
                mml_eng::add(mml_eng::level_certified);
                return true;
            }
        }
        mml_eng::add(mml_eng::contractions);
        auto next = level->contracted(group, ids, count, cache);
        // Contraction changes the representation only. Within-community edges
        // disappear from coarse adjacency but remain in the carried total.
        auto lower=BranchState(std::move(next), std::move(labels));
        lower.q_internal=std::move(q_internal);
        lower.q_squares=std::move(q_squares);
        lower.q_track=q_track;
        *this=std::move(lower);
        return false;
    }
};

#include "equal_intercept.h"

template<class W>
struct BranchScratch {
    std::vector<W> links;
    EqualInterceptScratch intercepts;
    PendingRowScratch<W> pending_rows;
    std::vector<bool> active;
    Labels targets;
    explicit BranchScratch(std::size_t n) : links(n), active(n, false) { targets.reserve(n); }

    void collect(BranchState<W>& s) {
        const int u = s.unit, source = s.group[u];
        s.cache.collect(*s.level, u, s.group, source, targets, links, active);
    }
    void clear() {
        for (int t : targets) {
            links[t] = 0;
            active[t] = false;
        }
    }
};

inline bool branch_prefers(int a, int b, int source) {
    return a == source || (b != source && a < b);
}

// Select at an exact endpoint (side 0), just to its right (+1) or left (-1).
// A floating comparison is used only if disjoint error bounds prove its sign.
// Integer conversions, the normalized resolution and products are rounded
// separately. On normal binary64 values a 32-epsilon bound comfortably covers
// all these roundoffs (ratio, degree, volume, two products, subtraction and
// final comparison). The additive 32*min_normal covers subnormal differences.
// The filter is restricted to machine-word weights. Ambiguity, arbitrary
// precision weights and nonfinite/underflowed scales go to exact integers.
// Two endpoint scans use the same rounded inputs for the candidate line.
// For arbitrary precision weights the comparison uses exact integers only.
struct BranchLineApprox {
    double links = 0, volume = 0;
};

template<class W>
BranchLineApprox branch_line_approx(const W& links, const W& volume) {
    if constexpr (std::is_same_v<W, Integer>) return {};
    else return {branch_double(links), branch_double(volume)};
}

#include "exact_endpoint_fast.h"

template<class W, bool direct = false>
class FiniteBranchWinner {
    const BranchState<W>& s;
    const BranchScratch<W>& work;
    const BranchBound& end;
    const W& degree;
    const int side, source;
    int best;
    const W* cached_links;

    const W& incumbent_links() const {
        if constexpr (direct) return *cached_links;
        else return work.links[best];
    }
    double scale = 0, best_value = 0, best_radius = 0;
    bool filter = false;
    std::optional<Integer> scaled_exact;

    void approximate(const BranchLineApprox& line, double& value, double& radius) const {
        constexpr double epsilon = 32 * std::numeric_limits<double>::epsilon();
        constexpr double absolute = 32 * std::numeric_limits<double>::min();
        const double penalty = scale * line.volume;
        value = line.links - penalty;
        radius = epsilon * (line.links + penalty) + absolute;
    }

    int exact_order(int t, const W& weight) {
        int order;
        if (s.volume[t] == s.volume[best] || end.num == 0) {
            mml_eng::add(mml_eng::endpoint_direct);
            order = weight > incumbent_links() ? 1 : (weight < incumbent_links() ? -1 : 0);
        } else {
            const auto route=mml_exact_endpoint::order(weight,incumbent_links(),s.volume[t],
                s.volume[best],degree,end.num,end.den,order);
            if (route==mml_exact_endpoint::Route::unlimited) {
                if (!scaled_exact) scaled_exact.emplace(Integer(degree) * end.num);
                const Integer diff = (Integer(weight) - incumbent_links()) * end.den -
                                     (Integer(s.volume[t]) - s.volume[best]) * *scaled_exact;
                order = diff.sign();
                if (auto* obs=mml_eng::current) {
                    auto& counters=obs->words;
                    const unsigned reason=std::is_same_v<W,Integer> ? 5u : filter ? 1u : 2u;
                    const auto cause=reason==5 ? mml_eng::exact_generic_graph :
                                     (filter ? mml_eng::exact_filter_overlap : mml_eng::exact_filter_unavailable);
                    ++counters[mml_eng::exact_endpoint_cpp];
                    // The observed products multiply two nonzero differences by
                    // positive integers. These bounds need no extra wide product.
                    if ((counters[cause]++ & 1023u)==0) {
                        mml_eng::Word bits=(*scaled_exact>0) ? 1+boost::multiprecision::msb(*scaled_exact) : 0;
                        if (weight!=incumbent_links())
                            bits=std::max<mml_eng::Word>(bits,1+boost::multiprecision::msb(end.den));
                        ++counters[mml_eng::exact_width_samples];
                        counters[mml_eng::sampled_proven_wide_products]+=(bits>64);
                        mml_eng::example(reason,bits,s.unit);
                    }
                }
            }
            else if (auto* obs=mml_eng::current) {
                static_assert(mml_eng::last_word>182,"new exact comparison counters need slots 180 through 182");
                ++obs->words[179u+static_cast<unsigned>(route)];
            }
        }
        if (order == 0 && side && s.volume[t] != s.volume[best])
            order = (s.volume[t] < s.volume[best] ? 1 : -1) * side;
        return order;
    }

public:
    FiniteBranchWinner(const BranchState<W>& state, const BranchScratch<W>& scratch,
                       const BranchBound& boundary, int boundary_side, const W& node_degree,
                       const BranchLineApprox& source_line, const W* source_weight = nullptr)
        : s(state), work(scratch), end(boundary), degree(node_degree), side(boundary_side),
          source(state.group[state.unit]), best(source), cached_links(source_weight) {
        if constexpr (!std::is_same_v<W, Integer>) {
            scale = end.approximate * branch_double(degree);
            filter = std::isnormal(scale) || end.num == 0;
            if (filter) approximate(source_line, best_value, best_radius);
        }
    }

    int winner() const { return best; }

    bool consider(int t, const BranchLineApprox& line) {
        return consider(t, line, work.links[t]);
    }

    bool consider(int t, const BranchLineApprox& line, const W& weight) {
        double value = 0, radius = 0;
        int order = 0;
        if (filter) {
            approximate(line, value, radius);
            const double delta = value - best_value, tolerance = radius + best_radius;
            if (delta > tolerance) order = 1;
            else if (delta < -tolerance) order = -1;
        }
        if (order) mml_eng::add(mml_eng::endpoint_filter_decided);
        if (order == 0) order = exact_order(t, weight);
        if (order < 0 || (order == 0 && !branch_prefers(t, best, source))) return false;
        best = t;
        if constexpr (direct) cached_links = &weight;
        best_value = value;
        best_radius = radius;
        return true;
    }
};

template<class W>
int branch_winner(const BranchState<W>& s, const BranchScratch<W>& work,
                  const BranchEnd& end, int side) {
    const int u = s.unit, source = s.group[u];
    if (!end) {
        int best = source;
        for (int c : work.targets) {
            if (s.volume[c] < s.volume[best] ||
                (s.volume[c] == s.volume[best] && (work.links[c] > work.links[best] ||
                 (work.links[c] == work.links[best] && branch_prefers(c, best, source))))) best = c;
        }
        return best;
    }
    const W degree = s.level->move_degree(u);
    const auto initial = branch_line_approx(work.links[source], s.volume[source]);
    FiniteBranchWinner<W> winner(s, work, *end, side, degree, initial);
    for (int t : work.targets)
        if (t != source) winner.consider(t, branch_line_approx(work.links[t], s.volume[t]));
    return winner.winner();
}

template<class W, bool direct>
inline void branch_offer_pair(const BranchState<W>& s, FiniteBranchWinner<W,direct>& left,
                              FiniteBranchWinner<W,direct>& right, int t, const W& weight) {
    const auto line = branch_line_approx(weight, s.volume[t]);
    const int incumbent = left.winner();
    if (incumbent != right.winner()) {
        left.consider(t, line, weight);
        right.consider(t, line, weight);
        return;
    }
    // The challenger's score minus the common winner's score is affine.
    // Losing at its most favorable endpoint implies losing at both;
    // consider() includes exact, one-sided and persistent tie rules.
    if (s.volume[t] >= s.volume[incumbent]) {
        if (left.consider(t, line, weight)) right.consider(t, line, weight);
    } else {
        if (right.consider(t, line, weight)) left.consider(t, line, weight);
    }
}

template<class W>
std::pair<int,int> branch_range_winners(const BranchState<W>& s, BranchScratch<W>& work,
                                        const BranchRange& range) {
    const int source = s.group[s.unit];
    if (work.targets.size() == 1) return {source, source};
    const int left_side = range.lc ? 0 : 1, right_side = range.rc ? 0 : -1;
    const W degree = s.level->move_degree(s.unit);
    if (!range.hi || range.point() || degree == 0) {
        const int first = branch_winner(s, work, range.lo, left_side);
        return {first, range.point() ? first : branch_winner(s, work, range.hi, right_side)};
    }
    const auto initial = branch_line_approx(work.links[source], s.volume[source]);
    FiniteBranchWinner<W> left(s, work, *range.lo, left_side, degree, initial);
    FiniteBranchWinner<W> right(s, work, *range.hi, right_side, degree, initial);
    const Labels* targets = &work.targets;
    if constexpr (!std::is_same_v<W, Integer>) {
        if (work.targets.size() >= 64 && range.lo->num > 0)
            targets = &work.intercepts.select(work.targets, work.links, s.volume, source);
    }
    for (int t : *targets)
        if (t != source) branch_offer_pair(s, left, right, t, work.links[t]);
    return {left.winner(), right.winner()};
}

// Read the cache's packed positive entries directly. A missing source is
// the zero-weight line and still wins exact ties. Both finite endpoint
// optimizers keep a reference to their exact winning link weight.
template<class W>
std::pair<int,int> branch_clean_winners(const BranchState<W>& s, BranchScratch<W>& work,
                                       const BranchRange& range, const W& degree,
                                       const std::vector<std::pair<int,W>>& sums, int source_pos) {
    const int source = s.group[s.unit];
    const std::size_t n = sums.size() + (source_pos < 0);
    mml_eng::add(mml_eng::clean_direct_rows);
    mml_eng::add(mml_eng::clean_direct_candidates,n);
    if (source_pos < 0) mml_eng::add(mml_eng::clean_direct_zero_source);
    if (n == 1) return {source, source};
    const W zero = 0;
    const W& own = source_pos < 0 ? zero : sums[source_pos].second;
    const auto initial = branch_line_approx(own,s.volume[source]);
    FiniteBranchWinner<W,true> left(s,work,*range.lo,range.lc ? 0 : 1,degree,initial,&own);
    FiniteBranchWinner<W,true> right(s,work,*range.hi,range.rc ? 0 : -1,degree,initial,&own);
    const Labels* reduced = nullptr;
    if (n >= 64 && range.lo->num > 0)
        reduced = work.intercepts.select_clean(sums,source_pos,s.volume);
    if (reduced) {
        for (int index : *reduced) {
            if (index == source_pos) continue;
            const auto& entry = sums[index];
            branch_offer_pair(s,left,right,entry.first,entry.second);
        }
    } else {
        for (const auto& entry : sums)
            if (entry.first != source) branch_offer_pair(s,left,right,entry.first,entry.second);
    }
    return {left.winner(), right.winner()};
}

// Only called when the endpoint decisions disagree. Sort by slope and keep
// the previous surviving line on a stack. A line exposed only at a single
// intersection can drop off the stack: at each knot we compare ALL candidates
// with the point tie rule and explicitly emit that point's decision.
template<class W>
std::vector<BranchPiece> branch_envelope(BranchState<W>& s, const BranchScratch<W>& work,
                                         const BranchRange& range, const Integer& total, int left, int right, bool retain_crossings = true) {
    const int u = s.unit, source = s.group[u];
    mml_eng::Stage tracing(mml_eng::envelope);
    mml_eng::add(mml_eng::envelopes);
    std::vector<BranchPiece> pieces;
    auto emit = [&](BranchEnd lo, BranchEnd hi, bool lc, bool rc, int target) {
        if (!pieces.empty() && pieces.back().target == target) {
            pieces.back().range.hi = std::move(hi);
            pieces.back().range.rc = rc;
        } else pieces.push_back({{std::move(lo), std::move(hi), lc, rc}, target});
    };

    // Two endpoint-winning lines give an exact certificate when they meet
    // on top of the envelope. Every challenger then lies below the left
    // winner at both ends of the left interval, and similarly on the
    // right. At infinity the right winner has maximal slope. The existing
    // point tie rule alone determines which target owns the knot.
    if (s.volume[left] > s.volume[right] && work.links[left] > work.links[right]) {
        const Integer rise = Integer(work.links[left]) - work.links[right];
        const Integer run = Integer(s.volume[left]) - s.volume[right];
        const Rational rho(rise, Integer(s.level->move_degree(u)) * run);
        // Endpoint coincidences, parallel lines and a strictly higher
        // challenger continue through the general envelope algorithm.
        if (range.lo->rho < rho && (!range.hi || rho < range.hi->rho)) {
            auto cut = std::make_shared<BranchBound>(rho, total);
            const int middle = branch_winner(s, work, cut, 0);
            if (middle == left || middle == right ||
                (Integer(work.links[middle]) - work.links[left]) * run ==
                    (Integer(s.volume[middle]) - s.volume[left]) * rise) {
                emit(range.lo, cut, range.lc, false, left);
                emit(cut, cut, true, true, middle);
                emit(cut, range.hi, false, range.rc, right);
                return pieces;
            }
        }
    }
    Labels order = work.targets;
    std::sort(order.begin(), order.end(), [&](int a, int b) {
        if (s.volume[a] != s.volume[b]) return s.volume[a] > s.volume[b];
        if (work.links[a] != work.links[b]) return work.links[a] > work.links[b];
        if (a == b) return false;
        return branch_prefers(a, b, source);
    });
    Labels hull;
    std::vector<Rational> knots; // knots[i] separates hull[i] and hull[i+1].
    for (int t : order) {
        if (!hull.empty() && s.volume[hull.back()] == s.volume[t]) continue;
        while (!hull.empty()) {
            const int p = hull.back();
            auto intersection = [&]() -> Rational {
                return Rational(Integer(work.links[p]) - work.links[t],
                                Integer(s.level->move_degree(u)) * (Integer(s.volume[p]) - s.volume[t]));
            };
            Rational cut = retain_crossings ? s.cache.cached_intersection(u, source, p, t, intersection) : intersection();
            if (knots.empty() || cut > knots.back()) {
                knots.push_back(std::move(cut));
                break;
            }
            hull.pop_back();
            knots.pop_back();
        }
        hull.push_back(t);
    }
    if (range.lc) emit(range.lo, range.lo, true, true, branch_winner(s, work, range.lo, 0));
    auto first = std::upper_bound(knots.begin(), knots.end(), range.lo->rho);
    std::size_t line = static_cast<std::size_t>(std::distance(knots.begin(), first));
    BranchEnd lo = range.lo;
    for (; line < knots.size() && (!range.hi || knots[line] < range.hi->rho); ++line) {
        auto cut = std::make_shared<BranchBound>(knots[line], total);
        emit(lo, cut, false, false, hull[line]);
        emit(cut, cut, true, true, branch_winner(s, work, cut, 0));
        lo = std::move(cut);
    }
    emit(lo, range.hi, false, false, hull[line]);
    if (range.hi && range.rc) emit(range.hi, range.hi, true, true, branch_winner(s, work, range.hi, 0));
    return pieces;
}

#include "simple_packed_score.h"
#include "rational_stay.h"

template<class W>
struct BranchInput {
    AncestorBudget& ancestors;
    const Network& original;
    const Integer& total;
    std::shared_ptr<const BranchLevel<W>> root;
    const std::vector<std::uint64_t>& thresholds;
    PositiveBudget<W> positive;
    std::size_t max_pending;

    BranchInput(const Network& graph, const Integer& total_degree,
                const std::vector<std::uint64_t>& thresholds_ref, AncestorBudget& shared_budget)
        : ancestors(shared_budget), original(graph), total(total_degree), root(std::make_shared<BranchLevel<W>>(graph, shared_budget.reverse_edges)),
          thresholds(thresholds_ref) {
        if constexpr (!std::is_same_v<W, Integer>)
            positive = PositiveBudget<W>(*root, total.convert_to<W>(), thresholds);
        // Use sequential prefix continuations when the pending snapshot budget is full.
        const std::size_t n = graph.volume.size();
        constexpr std::size_t budget = 64u * 1024u * 1024u;
        const std::size_t per_unit = sizeof(W) + (positive.enabled() ? sizeof(W) : 0) + 2 * sizeof(int) + 112u;
        const std::size_t bytes = n > (budget - 512) / per_unit ? budget : 512 + n * per_unit;
        max_pending = std::min<std::size_t>(4096, std::max<std::size_t>(2, budget / bytes));
    }
    BranchState<W> start(bool score_on_moves=false) const {
        Labels labels(original.volume.size());
        std::iota(labels.begin(), labels.end(), 0);
        BranchState<W> state(root, std::move(labels), positive.enabled());
        // Raw native calls can include self-loops. Keep the reference scorer's
        // diagonal convention there. Public Seurat input passes only u<v edges.
        state.q_track=score_on_moves && !original.weights->input_has_diagonal;
        if(state.q_track) for(const auto& d : root->degree) state.q_squares+=BranchProduct<W>(d)*d;
        return state;
    }
};

#include "paired_budget.h"
#include "multi_memory.h"
template<class W> struct BranchTask {
    BranchState<W> state;
    BranchRange range;
    std::unique_ptr<JoinRowBudget> parked{};
    bool from_prefix = false;
};

#include "stable_dag.h"

template<class W>
struct BranchOutput {
    StableMemo<W> stable;
    BranchScratch<W> scratch;
    IntervalData result;
    PartitionIndex ids;
    std::vector<W> score_volume;
    explicit BranchOutput(std::size_t n) : scratch(n) {}
};

// Ordinary tasks may queue or donate siblings. After a queue overflow,
// first_fork walks one whole child until its first split (or its one leaf).
// From there a continuation returns the exact interval it has completed.
// It can save a deeper parent while the shared optional budget has room.
enum class BranchWalk { ordinary, first_fork, left_leaf };
#include "paired_rows.h"
#include "multi_group.h"

template<bool share, BranchWalk walk = BranchWalk::ordinary, class W, class Donate>
void scan_branch_work(const BranchInput<W>& input, BranchTask<W> initial,
                      BranchOutput<W>& out, const std::vector<std::size_t>& upper_start, Donate donate,
                      BranchRange* first_leaf = nullptr, unsigned depth_left = AncestorBudget::extra_levels) {
    mml_eng::Stage movement(walk == BranchWalk::ordinary ? mml_eng::move : mml_eng::prefix_sweep);
    using State = BranchState<W>;
    const auto& original = input.original;
    const auto& total = input.total;
    const auto& root = input.root;
    auto& result = out.result;
    auto& scratch = out.scratch;
    auto record = [&](const State& leaf, const Labels& membership, const std::string& low, const std::string& high, bool lc, bool rc) {
        auto id = out.ids.try_emplace(membership, static_cast<int>(out.ids.size()) + 1);
        if(id.second) mml_budget::retained(membership.size());
        mml_eng::add(mml_eng::recorded_leaves);
        if constexpr (walk != BranchWalk::ordinary) mml_eng::add(mml_eng::prefix_sweep_leaves);
        if (id.second) mml_eng::add(mml_eng::worker_new_partitions);
        if constexpr (share) {
            if (id.second) {
                if(leaf.q_track) {
                    result.numerators.push_back(leaf.incremental_numerator(total));
#ifdef MML_RESEARCH_COUNTERS
                    mml_eng::add(mml_eng::scores_incremental);
#endif
                } else {
                    out.score_volume.resize(original.volume.size());
                    result.numerators.push_back(score_branch_partition(membership,*root,total,upper_start,out.score_volume));
                }
            }
        }
        append(result.segments, id.first->second, low, high, lc, rc);
    };
    std::deque<BranchTask<W>> pending;
    pending.push_back(std::move(initial));
    auto offer_pending = [&] {
        if constexpr (share) {
            // Older siblings usually leave more unexplored work. Move an
            // existing snapshot; the donor continues depth-first at the back.
            while (!pending.empty() && donate(pending.front())) pending.pop_front();
        }
    };
    // Transfer an entire exact interval, once, using the existing group barrier.
    // offer() only moves the task on success. A racing worker may take the last
    // slot; on rejection the caller gets the very same state back.
    auto handoff = [&](State& state, const BranchRange& interval) {
        if constexpr (share) {
            auto* p=mml_branch_pool::current;
            if (p && p->prefix_donation && p->wants_work()) {
                BranchTask<W> t{std::move(state), interval, {}, true};
                if (donate(t)) return true;
                state=std::move(t.state);
            }
        }
        return false;
    };
    while (!pending.empty()) {
        auto task = std::move(pending.back());
        pending.pop_back();
        task.parked.reset();
        auto& s = task.state;
        auto& range = task.range;
        if (mml_eng::current) { mml_eng::bounds(range.lo->text,range.hi ? range.hi->text : "Inf"); mml_eng::pending(pending.size()); }
        for (;;) {
            if ((s.unit & 255) == 0) {
                mml_eng::tick();
                poll_path_interrupt();
                offer_pending();
            }
            if(s.unit==0 && !s.changed && s.level==root && out.stable.can_skip(s,range))
                s.unit=static_cast<int>(s.group.size());
            if (s.unit == static_cast<int>(s.group.size())) {
                if(!s.changed && s.level==root) out.stable.remember(s);
                if (s.finish_sweep(range)) {
                    record(s, *s.labels, range.lo->text, range.hi ? range.hi->text : "Inf", range.lc, range.rc);
                    if constexpr (walk == BranchWalk::left_leaf) *first_leaf = range;
                    break;
                }
                continue;
            }
            if constexpr (!std::is_same_v<W,Integer>) {
                if (range.hi) {
                    const unsigned k=s.ordered_mask.run(s.unit,&range.hi->portable_volume_limit,&range.hi->portable_half_limit);
                    if(k) {
#ifdef MML_RESEARCH_COUNTERS
                        mml_eng::add(mml_eng::ordered_mask_runs);
                        mml_eng::add(mml_eng::ordered_mask_nodes,k);
#endif
                        s.unit+=static_cast<int>(k); continue;
                    }
                }
            }
            if (s.skip_block(range)) {
#ifdef MML_ENGINEERING_OBSERVER_H
                mml_eng::add(mml_eng::portable_blocks);
                mml_eng::add(mml_eng::portable_skipped_nodes,portable_stay::block_width);
#endif
                s.unit+=portable_stay::block_width;
                continue;
            }
            observe_branch_visit<walk,false>(s);
            if (settle_quick_move(s, range, input, out)) continue;
            const int source = s.group[s.unit];
            const auto ends = open_branch_move(s, range, scratch);
            if (ends.first == ends.last) {
                settle_open_move(s, ends, scratch);
                continue;
            }
            if (!ends.expanded) {
                // Exact split and point decisions always receive every candidate.
                mml_eng::add(mml_eng::clean_direct_splits);
                scratch.collect(s);
            }
            auto pieces = branch_envelope(s, scratch, range, total, ends.first, ends.last);
            s.volume[source] += s.level->degree[s.unit];
            scratch.clear();
            if constexpr (!std::is_same_v<W,Integer>) {
                const bool queue_room = walk == BranchWalk::ordinary && pending.size() + 2 <= input.max_pending;
                if (s.level == root && (depth_left || queue_room) && two_adjacent_children(range, pieces) &&
                    !paired_worker_needed<share>()) {
                    const int n = static_cast<int>(s.group.size());
                    AncestorBytes extra(s.ancestor_bytes(pieces));
                    s.cache.charge_skeleton(extra);
                    extra.allocation(n, sizeof(int));
                    extra.allocation(n, sizeof(unsigned char));
                    extra.allocation(n, sizeof(unsigned char));
                    AncestorLease checkpoint(input.ancestors, extra.value(), nullptr);
                    if (checkpoint) {
#ifdef MML_ENGINEERING_OBSERVER_H
                        mml_eng::add(mml_eng::paired_attempts);
#endif
                        auto rows = std::make_unique<JoinRowBudget>(input.ancestors);
                        State right(s);
                        right.apply(pieces.back().target);
                        s.cache.narrow_domain();
                        s.apply(pieces.front().target);
                        int split_lane = -1;
                        if (follow_paired_children<walk,share>(s, right, input, out, range, pieces, source, *rows, split_lane)) {
#ifdef MML_ENGINEERING_OBSERVER_H
                            mml_eng::add(mml_eng::paired_merges);
#endif
                            // The retained certificate can only cover its old (left) domain.
                            s.cache.new_domain();
                            continue;
                        }
#ifdef MML_ENGINEERING_OBSERVER_H
                        mml_eng::add(mml_eng::paired_fallbacks);
#endif
                        if (split_lane >= 0 && !paired_worker_needed<share>()) {
                            const bool queue_group = walk == BranchWalk::ordinary &&
                                                     pending.size() + multi_width <= input.max_pending;
                            if (queue_group || depth_left > 0) {
                                AncestorBytes need;
                                for (std::size_t j=2; j<multi_width; ++j) {
                                    need.allocation(1,s.ancestor_bytes(pieces));
                                    s.cache.charge_skeleton(need);
                                }
                                need.allocation(n,sizeof(int));
                                need.allocation(n,sizeof(unsigned char));
                                need.allocation(n,sizeof(unsigned char));
                                need.allocation(3 * multi_width,sizeof(BranchTask<W>));
                                auto hold = std::make_shared<MultiGroupHold>(input.ancestors,need.value());
                                if (*hold) {
                                    std::vector<BranchTask<W>> lanes;
                                    lanes.reserve(multi_width);
                                    if (collect_group(s,right,pieces,range,split_lane,input,out,rows,*hold,lanes)) {
                                        follow_group<walk,share>(lanes,input,out,range,*hold);
                                        // Each right lane keeps its row credit and the checkpoints
                                        // shared with any other lanes that are still parked.
                                        for (std::size_t j=1; j<lanes.size(); ++j)
                                            lanes[j].parked->retain_group(hold);
                                        if (queue_group) {
                                            for (std::size_t j=lanes.size(); j-- > 1;)
                                                pending.push_back(std::move(lanes[j]));
                                            offer_pending();
                                            s = std::move(lanes.front().state);
                                            range = std::move(lanes.front().range);
#ifdef MML_ENGINEERING_OBSERVER_H
                                            if (mml_eng::current) {
                                                mml_eng::bounds(range.lo->text,range.hi->text);
                                                mml_eng::pending(pending.size());
                                            }
#endif
                                            continue;
                                        }
#ifdef MML_ENGINEERING_OBSERVER_H
                                        if constexpr (walk==BranchWalk::ordinary)
                                            mml_eng::add(mml_eng::prefix_sweep_entries);
#endif
                                        for (auto& lane : lanes)
                                            scan_branch_work<share,BranchWalk::first_fork>(
                                                input,std::move(lane),out,upper_start,donate,nullptr,depth_left-1);
                                        if constexpr (walk==BranchWalk::left_leaf) *first_leaf=range;
                                        break;
                                    }
                                } else observe_group(GroupEvent::state_denied);
                            }
                        }

                        if (queue_room) {
                            pending.push_back({std::move(right), pieces.back().range, std::move(rows)});
                            offer_pending();
                            range = pieces.front().range;
#ifdef MML_ENGINEERING_OBSERVER_H
                            if (mml_eng::current) {
                                mml_eng::bounds(range.lo->text, range.hi->text);
                                mml_eng::pending(pending.size());
                            }
#endif
                            continue;
                        }
                        scan_branch_work<share,BranchWalk::first_fork>(input, BranchTask<W>{std::move(s), pieces.front().range},
                            out, upper_start, donate, nullptr, depth_left - 1);
                        rows.reset();
                        scan_branch_work<share,BranchWalk::first_fork>(input, BranchTask<W>{std::move(right), pieces.back().range},
                            out, upper_start, donate, nullptr, depth_left - 1);
                        if constexpr (walk == BranchWalk::left_leaf) *first_leaf = range;
                        break;
                    }
#ifdef MML_ENGINEERING_OBSERVER_H
                    mml_eng::add(mml_eng::paired_checkpoint_denied);
#endif
                }
            }

            auto drain_children = [&](unsigned remaining) {
                // The parent stays at this exact pre-move position while all
                // children consume disjoint pieces in their original order.
                mml_eng::add(mml_eng::deep_forks);
                for (const auto& piece : pieces) {
                    mml_eng::add(mml_eng::deep_children);
                    BranchRange rest = piece.range;
                    for (;;) {
                        State resumed(s);
                        resumed.apply(piece.target);
                        // Another piece still belongs to this worker. On a
                        // successful handoff, 'rest' is owned by the receiver.
                        if (&piece != &pieces.back() && handoff(resumed, rest)) break;
                        BranchRange covered{};
                        scan_branch_work<share, BranchWalk::left_leaf>(
                            input, BranchTask<W>{std::move(resumed), rest}, out,
                            upper_start, donate, &covered, remaining);
                        if (!covered.hi) break;
                        const bool at_end = rest.hi && covered.hi->rho == rest.hi->rho;
                        if (at_end && (covered.rc || !rest.rc)) break;
                        rest.lo = at_end ? rest.hi : covered.hi;
                        rest.lc = !covered.rc;
                    }
                }
            };
            if constexpr (walk == BranchWalk::left_leaf) {
                if constexpr (!std::is_same_v<W, Integer>) {
                    if (depth_left > 0) {
                        auto* coarse = s.level.get() == root.get() ? nullptr : &s.level->ancestor_charge;
                        AncestorLease lease(input.ancestors, s.ancestor_bytes(pieces), coarse);
                        if (lease) {
                            s.cache = SimpleMoveCacheT<W>(0);
                            drain_children(depth_left - 1);
                            *first_leaf = range;
                            break;
                        }
                        // Finish this left leaf using the original scanner.
                        // The next sibling can try again after leases expire.
                        depth_left = 0;
                    }
                }
                // Preserve the exact point ownership recorded by the envelope.
                range = std::move(pieces.front().range);
                if (mml_eng::current) mml_eng::bounds(range.lo->text, range.hi ? range.hi->text : "Inf");
                s.cache.narrow_domain();
                s.apply(pieces.front().target);
                // Returning a prefix transfers its exclusive responsibility
                // to the group. The parent resumes at its exact complement;
                // run() joins every outstanding owner before merging leaves.
                if (handoff(s,range)) { *first_leaf=range; break; }
                continue;
            } else if (walk == BranchWalk::first_fork || pending.size() + pieces.size() > input.max_pending) {
                // All children share this fixed pre-move state. Release the
                // move cache before cloning, just as for an ordinary sibling.
                s.cache = SimpleMoveCacheT<W>(0);
                if constexpr (walk == BranchWalk::ordinary) {
                    mml_eng::add(mml_eng::prefix_sweep_entries);
                    for (const auto& piece : pieces) {
                        State child(s);
                        child.apply(piece.target);
                        if (&piece != &pieces.back() && handoff(child,piece.range)) continue;
                        scan_branch_work<share, BranchWalk::first_fork>(
                            input, BranchTask<W>{std::move(child), piece.range}, out, upper_start, donate);
                    }
                } else {
                    drain_children(depth_left);
                }
                break;
            }
            for (std::size_t i = pieces.size(); i-- > 1;) {
                State sibling(s);
                sibling.apply(pieces[i].target);
                pending.push_back({std::move(sibling), std::move(pieces[i].range)});
            }
            offer_pending();
            range = std::move(pieces.front().range);
            if (mml_eng::current) { mml_eng::bounds(range.lo->text,range.hi ? range.hi->text : "Inf"); mml_eng::pending(pending.size()); }
            s.cache.narrow_domain();
            s.apply(pieces.front().target);
        }
    }
}

#include "shared_scan.h"

inline IntervalData scan_branch_interval(BranchRootCache& cache, const Network& graph, const Integer& total, const Rational& start,
                                         const std::optional<Rational>& limit, bool include_upper) {
    if (total == 0) return scan_interval_legacy(graph, total, start, limit, include_upper);
    auto lo = std::make_shared<BranchBound>(start / total, total);
    BranchEnd hi;
    if (limit) hi = *limit == start ? lo : std::make_shared<BranchBound>(*limit / total, total);
    const BranchRange domain{lo, hi, true, include_upper && bool(hi)};
    if (total <= std::numeric_limits<std::uint64_t>::max())
        return scan_branch_typed<std::uint64_t>(cache, graph, total, domain);
    if (total <= std::numeric_limits<Branch128>::max())
        return scan_branch_typed<Branch128>(cache, graph, total, domain);
    return scan_branch_typed<Integer>(cache, graph, total, domain);
}

#endif

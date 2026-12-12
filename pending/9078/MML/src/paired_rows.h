#ifndef MML_PAIRED_ROWS_H
#define MML_PAIRED_ROWS_H

// These helpers are shared with the ordinary scanner. An open move leaves the
// source degree deducted and its row in scratch until the caller closes it.
template<class W>
bool settle_quick_move(BranchState<W>& s, const BranchRange& range,
                       const BranchInput<W>& input, BranchOutput<W>& output) {
    const int u = s.unit, source = s.group[u];
    auto& result = output.result;
    if (s.first_inherited_sweep && s.level->inherited_singleton[u]) {
        ++result.inheritance_candidates;
        if (s.volume[source] == s.level->degree[u]) {
            ++result.inherited_stays;
            ++s.unit;
            return true;
        }
    }
    int winner;
    if (s.cache.domain_winner(u, source, winner)) {
        s.apply(winner);
        return true;
    }
    if (s.level == input.root && range.lo->floor_resolution >= input.thresholds[u] &&
        s.volume[source] == s.level->degree[u]) {
        ++result.root_threshold_stays;
        ++s.unit;
        return true;
    }
    if constexpr (!std::is_same_v<W, Integer>) {
        if (s.stay_code[u]) {
            const W remaining=s.volume[source]-s.level->degree[u];
            if (portable_stay::accepts(portable_stay::strength(s.stay_code[u]),remaining,
                    range.hi ? &range.hi->portable_volume_limit : nullptr)) {
#ifdef MML_ENGINEERING_OBSERVER_H
                mml_eng::add(mml_eng::portable_stays);
                if (!s.cache.clean_sums(u)) mml_eng::add(mml_eng::portable_cold_stays);
#endif
                ++s.unit;
                return true;
            }
        }
        if (!s.inside.empty() && input.positive.stays(u, s.level->degree[u],
                    s.inside[u], s.volume[source] - s.level->degree[u], range)) {
            if (!input.original.weights->input_has_diagonal) s.learn_majority(u);
            ++result.root_multicell_stays;
            ++s.unit;
            return true;
        }
    }
    return false;
}

struct MoveEnds { int first, last; bool expanded; };

template<class W>
MoveEnds open_branch_move(BranchState<W>& s, const BranchRange& range, BranchScratch<W>& scratch) {
    const int u = s.unit, source = s.group[u];
    const W& degree = s.level->degree[u];
    s.volume[source] -= degree;
    if constexpr (!std::is_same_v<W, Integer>) {
        if (range.hi && !range.point() && degree != 0) {
            if (const auto* row = s.cache.endpoint_sums(u, source, scratch.pending_rows)) {
                const int pos = s.cache.clean_source_position(u, source);
                auto winners = branch_clean_winners(s, scratch, range, s.level->move_degree(u), *row, pos);
                return {winners.first, winners.second, false};
            }
        }
    }
    scratch.collect(s);
    auto winners = branch_range_winners(s, scratch, range);
    return {winners.first, winners.second, true};
}

template<class W>
bool settle_open_move(BranchState<W>& s, const MoveEnds& ends, BranchScratch<W>& scratch) {
    const int u = s.unit, source = s.group[u];
    s.volume[source] += s.level->degree[u];
    if (ends.expanded) scratch.clear();
    if (ends.first != ends.last) return false;
    s.cache.remember_domain(u, source, ends.first);
    if (source==ends.first) s.train_stay(u,source);
    s.apply(ends.first);
    return true;
}

template<BranchWalk walk, bool paired, class W>
inline void observe_branch_visit(const BranchState<W>& s) {
#ifdef MML_ENGINEERING_OBSERVER_H
    if (auto* obs = mml_eng::current) {
        mml_eng::position(static_cast<mml_eng::Word>(s.unit) + 1, s.group.size());
        ++obs->words[mml_eng::visits];
        if constexpr (paired) ++obs->words[mml_eng::paired_visits];
        if constexpr (walk != BranchWalk::ordinary) ++obs->words[mml_eng::prefix_sweep_visits];
        if constexpr (std::is_same_v<W,Branch128>) {
            ++obs->words[mml_eng::arm128_nodes];
            obs->words[mml_eng::raw_wide_move_degrees] +=
                s.level->move_degree(s.unit) > std::numeric_limits<std::uint64_t>::max();
        } else if constexpr (std::is_same_v<W,Integer>) ++obs->words[mml_eng::arbitrary_nodes];
        else ++obs->words[mml_eng::native_u64_nodes];
    }
#endif
}

template<bool share>
bool paired_worker_needed() {
    if constexpr (share) return mml_branch_pool::current && mml_branch_pool::current->wants_work();
    return false;
}

inline bool two_adjacent_children(const BranchRange& parent, const std::vector<BranchPiece>& pieces) {
    if (!parent.hi || pieces.size() != 2) return false;
    const BranchRange& a = pieces.front().range;
    const BranchRange& b = pieces.back().range;
    return a.hi && b.hi && a.lo->rho == parent.lo->rho && a.lc == parent.lc &&
        a.hi->rho == b.lo->rho && a.rc != b.lc && b.hi->rho == parent.hi->rho && b.rc == parent.rc;
}

template<class W>
bool apply_identical_row(BranchState<W>& left, BranchState<W>& right, const BranchRange& parent,
                         BranchScratch<W>& scratch, int u, int source,
                         const std::vector<unsigned char>& unequal_volume, unsigned differences) {
    if (unequal_volume[source]) return false;
    const W& degree = left.level->degree[u];
    const auto* row = left.cache.endpoint_sums(u, source, scratch.pending_rows);
    int first = -1, last = -2;
    if (row) {
        if (differences)
            for (const auto& target : *row) if (unequal_volume[target.first]) return false;
        left.volume[source] -= degree;
        std::tie(first,last) = branch_clean_winners(left, scratch, parent, left.level->move_degree(u),
                                                    *row, left.cache.clean_source_position(u,source));
        left.volume[source] += degree;
    } else {
        scratch.collect(left);
        const bool equal = !differences || std::none_of(scratch.targets.begin(), scratch.targets.end(),
                                [&](int group) { return unequal_volume[group]; });
        if (equal) {
            left.volume[source] -= degree;
            std::tie(first,last) = branch_range_winners(left, scratch, parent);
            left.volume[source] += degree;
        }
        scratch.clear();
    }
    if (first != last) return false;
    left.cache.remember_domain(u, source, first);
    // Only this child's own clean row can support a certificate across later edits.
    if (right.cache.clean_sums(u)) right.cache.remember_domain(u, source, first);
    left.apply(first);
    right.apply(first);
    return true;
}

template<BranchWalk walk, bool share, class W>
bool follow_paired_children(BranchState<W>& left, BranchState<W>& right,
                            const BranchInput<W>& input, BranchOutput<W>& output,
                            const BranchRange& parent, const std::vector<BranchPiece>& pieces,
                            int original_source, JoinRowBudget& row_credit, int& split_lane) {
    const auto& a = pieces.front().range;
    const auto& b = pieces.back().range;
    const int n = static_cast<int>(left.group.size());
#ifdef MML_ENGINEERING_OBSERVER_H
    mml_eng::Stage stage(mml_eng::paired_move);
    mml_eng::PairedBounds bounds(parent.lo->text, parent.hi->text);
#endif
    std::vector<unsigned char> unequal_volume(n), paid(n);
    std::vector<int> changed_neighbors(n);
    unsigned differences = 0;
    auto update_volume = [&](int group) {
        const bool unequal = left.volume[group] != right.volume[group];
        if (unequal_volume[group] != unequal) {
            unequal_volume[group] = unequal;
            if (unequal) ++differences; else --differences;
        }
    };
    update_volume(original_source);
    update_volume(pieces[0].target);
    update_volume(pieces[1].target);
    int distinct = 1;
    auto mark = [&](int u, int step) {
        left.level->raw_edges(u, 0, [&](int v, const W&) { changed_neighbors[v] += step; });
    };
    mark(left.unit - 1, 1);
    for (int lap = 0; lap < 2; ++lap) {
        for (int i = 0; i < n; ++i) {
            if ((i & 255) == 0) {
                poll_path_interrupt();
#ifdef MML_ENGINEERING_OBSERVER_H
                mml_eng::tick();
#endif
                if (paired_worker_needed<share>()) {
#ifdef MML_ENGINEERING_OBSERVER_H
                    mml_eng::add(mml_eng::paired_pool_yields);
#endif
                    return false;
                }
            }
            if (left.unit == n || right.unit == n) {
                if (left.unit != right.unit || !left.changed || !right.changed) return false;
                left.unit = right.unit = 0;
                left.changed = right.changed = false;
                left.first_inherited_sweep = right.first_inherited_sweep = false;
            }
            const int u = left.unit;
            // Both children are at u. A stayed node edits no membership,
            // volume or dependency. Skip only as far as both independently
            // certify, and stop at the same polling and lap boundaries.
            if (portable_stay::lockstep_mask_enabled() && a.hi && b.hi) {
                unsigned k=left.ordered_mask.run(u,&a.hi->portable_volume_limit,&a.hi->portable_half_limit);
                if(k) k=std::min(k,right.ordered_mask.run(u,&b.hi->portable_volume_limit,&b.hi->portable_half_limit));
                if(k) {
                    k=std::min(k,std::min(unsigned(n-i),256u-(unsigned(i)&255u)));
#ifdef MML_RESEARCH_COUNTERS
                    mml_eng::add(mml_eng::ordered_mask_runs,2);
                    mml_eng::add(mml_eng::ordered_mask_nodes,2*k);
                    mml_eng::add(mml_eng::ordered_pair_nodes,2*k);
#endif
                    left.unit+=k; right.unit+=k; i+=int(k)-1;
                    continue;
                }
            }
            const int left_source = left.group[u], right_source = right.group[u];
#ifdef MML_ENGINEERING_OBSERVER_H
            bounds.select(a.lo->text, a.hi->text);
#endif
            observe_branch_visit<walk,true>(left);
            bool left_done = settle_quick_move(left, a, input, output);
#ifdef MML_ENGINEERING_OBSERVER_H
            bounds.select(b.lo->text, b.hi->text);
#endif
            observe_branch_visit<walk,true>(right);
            bool right_done = settle_quick_move(right, b, input, output);
            if (!left_done && !right_done && left_source == right_source && !changed_neighbors[u]) {
#ifdef MML_ENGINEERING_OBSERVER_H
                bounds.select(parent.lo->text, parent.hi->text);
                mml_eng::add(mml_eng::paired_row_tests);
#endif
                if (apply_identical_row(left, right, parent, output.scratch, u, left_source, unequal_volume, differences)) {
                    left_done = right_done = true;
#ifdef MML_ENGINEERING_OBSERVER_H
                    mml_eng::add(mml_eng::paired_shared_rows);
                    if constexpr (share)
                        if (mml_branch_pool::current) mml_eng::add(mml_eng::paired_pool_shared_rows);
#endif
                }
            }
            if (!left_done) {
#ifdef MML_ENGINEERING_OBSERVER_H
                bounds.select(a.lo->text, a.hi->text);
#endif
                const auto ends = open_branch_move(left, a, output.scratch);
                if (!settle_open_move(left, ends, output.scratch)) { split_lane=0; return false; }
            }
            if (!right_done) {
#ifdef MML_ENGINEERING_OBSERVER_H
                bounds.select(b.lo->text, b.hi->text);
#endif
                if (!paid[u]) {
                    std::size_t neighbors;
                    if constexpr (std::is_same_v<W,Branch128>) {
                        neighbors = input.root->compact ? input.root->compact->rows[u].neighbors.size() :
                                                         input.root->adjacency[u].size();
                    } else neighbors = input.root->adjacency[u].size();
                    if (!right.cache.reserve_join_row(u, neighbors, row_credit)) {
#ifdef MML_ENGINEERING_OBSERVER_H
                        mml_eng::add(mml_eng::paired_row_budget_denied);
#endif
                        return false;
                    }
                    paid[u] = true;
                }
                const auto ends = open_branch_move(right, b, output.scratch);
                if (!settle_open_move(right, ends, output.scratch)) { split_lane=1; return false; }
            }
            const int after_left = left.group[u], after_right = right.group[u];
            if (after_left != left_source || after_right != right_source) {
                update_volume(left_source);
                update_volume(right_source);
                update_volume(after_left);
                update_volume(after_right);
            }
            const int delta = int(after_left != after_right) - int(left_source != right_source);
            if (delta) { distinct += delta; mark(u, delta); }
        }
        if (!distinct && left.level == right.level && left.unit == right.unit &&
            left.changed == right.changed && left.first_inherited_sweep == right.first_inherited_sweep &&
            left.group == right.group && (left.labels == right.labels || *left.labels == *right.labels) &&
            left.volume == right.volume && left.inside == right.inside) return true;
        if (distinct > 3) break;
    }
    return false;
}
#endif

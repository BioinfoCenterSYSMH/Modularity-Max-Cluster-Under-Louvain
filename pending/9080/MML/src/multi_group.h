#ifndef MML_MULTI_GROUP_H
#define MML_MULTI_GROUP_H

constexpr std::size_t multi_width = 4;
enum class GroupEvent : unsigned {
    attempts, groups3, groups4, visits3, visits4, shared3, shared4, prefix3, prefix4, pool3, pool4,
    merges, width_returns, state_denied, row_denied, pool_yields, prefix_batches, shared2, visits2
};
inline void observe_group(GroupEvent event) {
#ifdef MML_ENGINEERING_OBSERVER_H
    if (auto* recorder = mml_eng::current)
        ++recorder->words[mml_eng::multi_attempts + static_cast<unsigned>(event)];
#endif
}
class GroupLocation {
#ifdef MML_ENGINEERING_OBSERVER_H
    mml_eng::Stage stage;
    mml_eng::PairedBounds bounds;
public:
    explicit GroupLocation(const BranchRange& range)
        : stage(mml_eng::multi_move), bounds(range.lo->text, range.hi->text) {}
    void select(const BranchRange& range) { bounds.select(range.lo->text, range.hi->text); }
#else
public:
    explicit GroupLocation(const BranchRange&) {}
    void select(const BranchRange&) {}
#endif
};

template<class W>
std::size_t group_row_size(const BranchState<W>& state, int node) {
    if constexpr (std::is_same_v<W,Branch128>)
        if (state.level->compact) return state.level->compact->rows[node].neighbors.size();
    return state.level->adjacency[node].size();
}

template<class W>
std::vector<BranchPiece> classify_group_lane(BranchState<W>& state, const BranchRange& range,
                                              const BranchInput<W>& input, BranchScratch<W>& scratch) {
    const int node = state.unit, source = state.group[node];
    state.volume[source] -= state.level->degree[node];
    scratch.collect(state);
    auto ends = branch_range_winners(state, scratch, range);
    std::vector<BranchPiece> pieces;
    if (ends.first == ends.second) pieces.push_back({range, ends.first});
    else pieces = branch_envelope(state, scratch, range, input.total, ends.first, ends.second, false);
    scratch.clear();
    state.volume[source] += state.level->degree[node];
    return pieces;
}

template<class W>
void append_group_children(BranchTask<W>&& parent, const std::vector<BranchPiece>& pieces,
                           std::vector<BranchTask<W>>& result, const BranchInput<W>& input) {
    if (pieces.empty()) {
        result.push_back(std::move(parent)); // This lane already completed the node.
        return;
    }
    const auto first = result.size();
    result.push_back(std::move(parent));
    for (std::size_t i = 1; i < pieces.size(); ++i) {
        BranchState<W> sibling(result[first].state);
        sibling.apply(pieces[i].target);
        result.push_back({std::move(sibling), pieces[i].range, std::make_unique<JoinRowBudget>(input.ancestors)});
    }
    auto& left = result[first];
    if (pieces.size() > 1) left.state.cache.narrow_domain();
    left.state.apply(pieces[0].target);
    left.range = pieces[0].range;
}

template<class W>
bool collect_group(BranchState<W>& left, BranchState<W>& right, const std::vector<BranchPiece>& parents,
                   const BranchRange& whole, int split_lane, const BranchInput<W>& input, BranchOutput<W>& output,
                   std::unique_ptr<JoinRowBudget>& right_rows, MultiGroupHold& hold,
                   std::vector<BranchTask<W>>& lanes) {
    const int node = split_lane == 0 ? left.unit : right.unit;
    if (node < 0 || node >= static_cast<int>(left.group.size()) ||
        (left.unit != node && left.unit != node + 1) || (right.unit != node && right.unit != node + 1)) return false;
    observe_group(GroupEvent::attempts);
    GroupLocation location(whole);
#ifdef MML_ENGINEERING_OBSERVER_H
    mml_eng::position(static_cast<mml_eng::Word>(node)+1,left.group.size());
#endif
    location.select(parents[1].range);
    if (right.unit == node && !right.cache.reserve_join_row(node, group_row_size(right,node), *right_rows)) {
        observe_group(GroupEvent::row_denied);
        return false;
    }
    std::array<std::vector<BranchPiece>,2> options;
    if (left.unit == node) {
        location.select(parents[0].range);
        options[0] = classify_group_lane(left, parents[0].range, input, output.scratch);
    }
    if (right.unit == node) {
        location.select(parents[1].range);
        options[1] = classify_group_lane(right, parents[1].range, input, output.scratch);
    }
    location.select(whole);
    const auto width = std::max<std::size_t>(1,options[0].size()) + std::max<std::size_t>(1,options[1].size());
    if (width < 3 || width > multi_width) { observe_group(GroupEvent::width_returns); return false; }
    if (!hold.retain(options.data(),options.size())) { observe_group(GroupEvent::state_denied); return false; }
    append_group_children(BranchTask<W>{std::move(left),parents[0].range}, options[0], lanes, input);
    append_group_children(BranchTask<W>{std::move(right),parents[1].range,std::move(right_rows)}, options[1], lanes, input);
    return true;
}

template<class W>
bool settle_group_row(std::vector<BranchTask<W>>& lanes, int node, int source, const BranchRange& range,
                      const std::vector<unsigned char>& unequal, unsigned differences, BranchScratch<W>& scratch) {
    if (unequal[source]) return false;
    auto& state = lanes.front().state;
    const auto* row = state.cache.endpoint_sums(node,source,scratch.pending_rows);
    int first = -1, last = -2;
    if (row) {
        if (differences) for (const auto& target : *row) if (unequal[target.first]) return false;
        state.volume[source] -= state.level->degree[node];
        std::tie(first,last) = branch_clean_winners(state,scratch,range,state.level->move_degree(node),
                                                     *row,state.cache.clean_source_position(node,source));
        state.volume[source] += state.level->degree[node];
    } else {
        scratch.collect(state);
        const bool same = !differences || std::none_of(scratch.targets.begin(),scratch.targets.end(),
                                                      [&](int target){return unequal[target];});
        if (same) {
            state.volume[source] -= state.level->degree[node];
            std::tie(first,last) = branch_range_winners(state,scratch,range);
            state.volume[source] += state.level->degree[node];
        }
        scratch.clear();
    }
    if (first != last) return false;
    for (auto& lane : lanes) {
        auto& member = lane.state;
        if (&member == &state || member.cache.clean_sums(node)) member.cache.remember_domain(node,source,first);
        member.apply(first);
    }
    return true;
}

template<BranchWalk walk, bool share, class W>
void follow_group(std::vector<BranchTask<W>>& lanes, const BranchInput<W>& input, BranchOutput<W>& output,
                  const BranchRange& whole, MultiGroupHold& hold) {
    const int n = static_cast<int>(lanes.front().state.group.size());
    GroupLocation location(whole);
    if constexpr (walk != BranchWalk::ordinary) observe_group(GroupEvent::prefix_batches);
    std::vector<int> changed_neighbors(n);
    std::vector<unsigned char> unequal_volume(n), paid(n);
    std::array<int,multi_width> distance{};
    unsigned volume_differences = 0;
    auto update_volume = [&](int group) {
        bool unequal = false;
        for (std::size_t j = 1; j < lanes.size(); ++j)
            unequal |= lanes[j].state.volume[group] != lanes[0].state.volume[group];
        if (static_cast<bool>(unequal_volume[group]) != unequal) {
            unequal_volume[group] = unequal;
            if (unequal) ++volume_differences; else --volume_differences;
        }
    };
    auto group_differs = [&](int node) {
        for (std::size_t j = 1; j < lanes.size(); ++j)
            if (lanes[j].state.group[node] != lanes[0].state.group[node]) return true;
        return false;
    };
    auto mark = [&](int node, int delta) {
        lanes[0].state.level->raw_edges(node,0,[&](int other,const W&){changed_neighbors[other] += delta;});
    };
    auto yield_to_pool = [&]() {
        poll_path_interrupt();
#ifdef MML_ENGINEERING_OBSERVER_H
        mml_eng::tick();
#endif
        if (!paired_worker_needed<share>()) return false;
        observe_group(GroupEvent::pool_yields);
        return true;
    };
    for (int i = 0; i < n; ++i) {
        if ((i & 255) == 0 && yield_to_pool()) return;
        update_volume(i);
        if (group_differs(i)) mark(i,1);
        for (std::size_t j = 1; j < lanes.size(); ++j)
            distance[j] += lanes[j-1].state.group[i] != lanes[j].state.group[i];
    }
    std::int64_t remaining = 2 * std::int64_t(n);
    for (unsigned generation = 0; generation < 32 && remaining > 0; ++generation) {
        const auto width = lanes.size();
        if (width == 3) observe_group(GroupEvent::groups3);
        if (width == 4) observe_group(GroupEvent::groups4);
        std::fill(paid.begin(),paid.end(),0);
        bool regrouped = false;
        for (std::int64_t step = 0; remaining-- > 0; ++step) {
            if ((step & 255) == 0 && yield_to_pool()) return;
            int u = lanes[0].state.unit;
            if (u == n) {
                for (const auto& lane : lanes) if (!lane.state.changed) return;
                for (auto& lane : lanes) {
                    lane.state.changed = false;
                    lane.state.unit = 0;
                    lane.state.first_inherited_sweep = false;
                }
                u = 0;
            }
            // The old multi walker also tests convergence every 256 rows.
            // Enter that row normally. Never skip across it or the two-lap cap.
            if ((step&255)!=0 && portable_stay::lockstep_mask_enabled()) {
                unsigned k=std::min<std::int64_t>(256-(step&255),remaining+1);
                for (const auto& lane:lanes) {
                    const auto& hi=lane.range.hi;
                    if(!hi) {k=0; break;}
                    k=std::min(k,lane.state.ordered_mask.run(u,&hi->portable_volume_limit,&hi->portable_half_limit));
                    if(!k) break;
                }
                if(k) {
#ifdef MML_RESEARCH_COUNTERS
                    mml_eng::add(mml_eng::ordered_mask_runs,width);
                    mml_eng::add(mml_eng::ordered_mask_nodes,k*width);
                    mml_eng::add(mml_eng::ordered_multi_nodes,k*width);
#endif
                    for(auto& lane:lanes) lane.state.unit+=k;
                    remaining-=k-1; step+=k-1; continue;
                }
            }
            std::array<int,multi_width> source{};
            std::array<bool,multi_width> done{};
            bool all_defer = true, was_different = false;
            for (std::size_t j = 0; j < width; ++j) {
                auto& lane = lanes[j];
                source[j] = lane.state.group[u];
                was_different |= source[j] != source[0];
                location.select(lane.range);
                observe_branch_visit<walk,false>(lane.state);
                done[j] = settle_quick_move(lane.state,lane.range,input,output);
                all_defer &= !done[j];
            }
            observe_group(width == 4 ? GroupEvent::visits4 : width == 3 ? GroupEvent::visits3 : GroupEvent::visits2);
            location.select(whole);
            if (all_defer && !was_different && !changed_neighbors[u] &&
                settle_group_row(lanes,u,source[0],whole,unequal_volume,volume_differences,output.scratch)) {
                observe_group(width == 4 ? GroupEvent::shared4 : width == 3 ? GroupEvent::shared3 : GroupEvent::shared2);
                if constexpr (walk != BranchWalk::ordinary) {
                    if (width == 3) observe_group(GroupEvent::prefix3);
                    if (width == 4) observe_group(GroupEvent::prefix4);
                }
                if constexpr (share) {
                    if (width == 3) observe_group(GroupEvent::pool3);
                    if (width == 4) observe_group(GroupEvent::pool4);
                }
                done.fill(true);
            }
            auto reserve_row = [&](std::size_t j) {
                if (!j || (paid[u] & (1u<<j))) return true;
                auto& lane = lanes[j];
                if (!lane.state.cache.reserve_join_row(u,group_row_size(lane.state,u),*lane.parked)) {
                    observe_group(GroupEvent::row_denied);
                    return false;
                }
                paid[u] |= 1u<<j;
                return true;
            };
            bool split = false;
            for (std::size_t j = 0; j < width; ++j) if (!done[j]) {
                auto& lane = lanes[j];
                location.select(lane.range);
                if (!reserve_row(j)) return;
                const auto ends = open_branch_move(lane.state,lane.range,output.scratch);
                if (!settle_open_move(lane.state,ends,output.scratch)) { split = true; break; }
            }
            if (split) {
                if (width == multi_width) { observe_group(GroupEvent::width_returns); return; }
                std::array<std::vector<BranchPiece>,multi_width> options;
                std::array<std::size_t,multi_width> parent{};
                std::size_t next = 0;
                for (std::size_t j = 0; j < width; ++j) {
                    auto& lane = lanes[j];
                    if (lane.state.unit == u) {
                        location.select(lane.range);
                        if (!reserve_row(j)) return;
                        options[j] = classify_group_lane(lane.state,lane.range,input,output.scratch);
                    }
                    const auto count = std::max<std::size_t>(1,options[j].size());
                    if (count > multi_width - next) { observe_group(GroupEvent::width_returns); return; }
                    for (std::size_t k = 0; k < count; ++k) parent[next++] = j;
                }
                if (next <= width) { observe_group(GroupEvent::width_returns); return; }
                if (!hold.retain(options.data(),width)) { observe_group(GroupEvent::state_denied); return; }
                // The parent endpoints remain valid even during an allocation failure in a move.
                location.select(whole);
                std::vector<BranchTask<W>> fresh;
                fresh.reserve(next);
                for (std::size_t j = 0; j < width; ++j) append_group_children(std::move(lanes[j]),options[j],fresh,input);
                const auto previous = distance;
                for (std::size_t j = 1; j < next; ++j) {
                    const auto a = parent[j-1], b = parent[j];
                    distance[j] = (a == b ? 0 : previous[b]) - int(source[a] != source[b]) +
                                  int(fresh[j-1].state.group[u] != fresh[j].state.group[u]);
                }
                lanes = std::move(fresh);
                const int delta = int(group_differs(u)) - int(was_different);
                if (delta) mark(u,delta);
                for (std::size_t j = 0; j < width; ++j) update_volume(source[j]);
                for (const auto& lane : lanes) update_volume(lane.state.group[u]);
                regrouped = true;
                break;
            }
            bool changed = false;
            for (std::size_t j = 0; j < width; ++j) changed |= lanes[j].state.group[u] != source[j];
            if (changed) {
                for (std::size_t j = 0; j < width; ++j) {
                    update_volume(source[j]);
                    update_volume(lanes[j].state.group[u]);
                }
                const int delta = int(group_differs(u)) - int(was_different);
                if (delta) mark(u,delta);
                for (std::size_t j = 1; j < width; ++j)
                    distance[j] += int(lanes[j-1].state.group[u] != lanes[j].state.group[u]) - int(source[j-1] != source[j]);
            }
            if (changed || (step & 255) == 0) for (std::size_t j = 1; j < width; ++j) {
                if (distance[j]) continue;
                auto& a = lanes[j-1].state;
                const auto& b = lanes[j].state;
                if (a.changed != b.changed || a.unit != b.unit || a.first_inherited_sweep != b.first_inherited_sweep ||
                    a.level != b.level || a.group != b.group || (a.labels != b.labels && *a.labels != *b.labels) || a.volume != b.volume || a.inside != b.inside) continue;
                location.select(whole);
                a.cache.new_domain();
                lanes[j-1].range.hi = lanes[j].range.hi;
                lanes[j-1].range.rc = lanes[j].range.rc;
                for (std::size_t k = j; k+1 < width; ++k) distance[k] = distance[k+1];
                lanes.erase(lanes.begin()+j);
                observe_group(GroupEvent::merges);
                if (lanes.size() == 1) return;
                regrouped = true;
                break;
            }
            if (regrouped) break;
        }
        if (!regrouped) return;
    }
}
#endif

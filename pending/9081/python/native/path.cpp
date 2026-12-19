#include "types.h"
#include "interval_threads.h"
#include "branch_pool.h"
#include "path_common.h"
#include <boost/multiprecision/cpp_int.hpp>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <type_traits>
#include <map>
#include <memory>
#include <numeric>
#include <optional>
#include <limits>
#include <set>
#include <vector>

namespace {
using namespace mml_path_common;
using Neighbours = std::map<int, Integer>;

// Cross-unit edges are stored twice. A unit's volume retains the contribution
// of edges internal to it, including after contraction.
struct Network {
    std::vector<Neighbours> adjacency;
    std::vector<Integer> volume;
    explicit Network(int n) : adjacency(n), volume(n) {}
    void add_edge(int u, int v, const Integer& weight) {
        adjacency[u][v] += weight;
        adjacency[v][u] += weight;
    }
};

#include "simple_reuse.h"

// The stored choices precede the first visit whose winner can change at
// the next crossing. Their own first future crossing remains a constraint
// on every subsequent trace that reuses this prefix.
struct Prefix {
    Labels choices;
    Integer next_num = 0, next_den = 0;
    bool end_closed = true;
};

struct Trace {
    const Prefix& inherited;
    const Integer& total;
    Integer num, den;
    bool right, start_closed = true, end_closed = true;
    Integer next_num = 0, next_den = 0;

    Labels choices;
    std::size_t visit = 0, prefix_length = 0;
    std::size_t last_recorded_visit = std::numeric_limits<std::size_t>::max();
    bool closed_before_visit = true, prefix_closed = true;
    Integer prefix_num = 0, prefix_den = 0;
    // Limit move history per vector and worker. Beyond this length the
    // scanner recomputes a visit normally.
    static constexpr std::size_t choice_limit = 4 * 1024 * 1024;

    Trace(const Rational& start, bool right_limit, const Prefix& prefix, const Integer& weight)
        : inherited(prefix), total(weight), right(right_limit) {
        // In rho=r/(2W), all gain comparisons share a smaller integer scale.
        const Rational rho = total == 0 ? Rational(0) :
            Rational(numerator(start), denominator(start) * total);
        num = numerator(rho);
        den = denominator(rho);
        if (right) {
            next_num = prefix.next_num;
            next_den = prefix.next_den;
            end_closed = prefix.end_closed;
        }
    }

    void finish_visit(int target) {
        if (right && choices.size() < choice_limit) choices.push_back(target);
        ++visit;
    }

    Prefix take_prefix() {
        if (prefix_length == 0) return {};
        choices.resize(prefix_length);
        return {std::move(choices), std::move(prefix_num), std::move(prefix_den), prefix_closed};
    }

    // At an exact tie, the smaller penalty wins immediately to the right.
    int compare(const Integer& links, const Integer& volumes, const Integer& scaled_degree,
                int& at_point) const {
        const Integer delta = links * den - volumes * scaled_degree;
        at_point = delta.sign();
        return at_point != 0 || !right ? at_point : -volumes.sign();
    }

    // Keep the earliest crossing, with its deterministic tie decision. The
    // snapshot predates the entire visit, including other tied challengers.
    void constrain(const Integer& a, const Integer& b, bool wins_tie) {
        const int order = next_den == 0 ? -1 : Integer(a * next_den).compare(Integer(next_num * b));
        if (order == 0) end_closed = end_closed && wins_tie;
        if (order < 0) {
            if (last_recorded_visit != visit) {
                last_recorded_visit = visit;
                prefix_length = visit <= choice_limit ? visit : 0;
                prefix_closed = closed_before_visit;
                prefix_num = next_num;
                prefix_den = next_den;
            }
            end_closed = wins_tie;
            next_num = a;
            next_den = b;
        }
    }

    std::optional<Rational> next() const {
        if (next_den == 0) return std::nullopt;
        return Rational(total * next_num, next_den);
    }
};

Labels move_units(const Network& g, Trace& trace) {
    int n = static_cast<int>(g.volume.size());
    Labels group(n);
    std::iota(group.begin(), group.end(), 0);
    std::vector<Integer> volume = g.volume;
    std::vector<Integer> links(n);
    std::vector<Integer> scaled_degree(n);
    for (int u = 0; u < n; ++u) scaled_degree[u] = g.volume[u] * trace.num;
    std::vector<bool> active(n, false);
    Labels targets;
    targets.reserve(n);
    SimpleMoveCache cache(n);
    bool changed;
    do {
        poll_path_interrupt();
        changed = false;
        for (int u = 0; u < n; ++u) {
            const int source = group[u];
            trace.closed_before_visit = trace.end_closed;
            if (trace.visit < trace.inherited.choices.size()) {
                int best = trace.inherited.choices[trace.visit];
                if (best != source) {
                    cache.moved(g, u, source, best);
                    volume[source] -= g.volume[u];
                    volume[best] += g.volume[u];
                    group[u] = best;
                    changed = true;
                }
                trace.finish_visit(best);
                continue;
            }
            cache.collect(g, u, group, source, targets, links, active);
            volume[source] -= g.volume[u];
            const int best = simple_cached_choice(cache, u, source, targets, links, volume,
                                                  g.volume[u], scaled_degree[u], trace);
            for (int target : targets) {
                links[target] = 0;
                active[target] = false;
            }
            volume[best] += g.volume[u];
            group[u] = best;
            if (best != source) {
                cache.moved(g, u, source, best);
                changed = true;
            }
            trace.finish_visit(best);
        }
    } while (changed);
    // Canonicalize in vertex order. Contracted units are therefore always
    // visited in increasing order of their smallest original cell index.
    Labels ids(n, -1);
    int count = 0;
    for (int& id : group) {
        if (ids[id] < 0) ids[id] = count++;
        id = ids[id];
    }
    return group;
}

Network contract(const Network& g, const Labels& group, int count) {
    Network coarse(count);
    for (int u = 0; u < static_cast<int>(group.size()); ++u) {
        coarse.volume[group[u]] += g.volume[u];
        for (const auto& [v, w] : g.adjacency[u]) {
            if (u < v && group[u] != group[v]) coarse.add_edge(group[u], group[v], w);
        }
    }
    return coarse;
}

Labels run(const Network& original, Trace& trace) {
    Labels labels(original.volume.size());
    std::iota(labels.begin(), labels.end(), 0);
    const Network* current = &original;
    Network coarse(0);
    for (;;) {
        Labels group = move_units(*current, trace);
        int count = 1 + *std::max_element(group.begin(), group.end());
        for (int& label : labels) label = group[label];
        if (count == static_cast<int>(group.size())) return labels;
        coarse = contract(*current, group, count);
        current = &coarse;
    }
}

// All partitions share the denominator (2W)^2, so their integer numerators
// determine both the maximum and exact ties, even for stored binary weights.
Integer classic_score(const Network& graph, const Labels& labels, const Integer& twice_weight) {
    std::vector<Integer> volume(graph.volume.size());
    Integer internal = 0;
    for (int u = 0; u < static_cast<int>(labels.size()); ++u) {
        volume[labels[u]] += graph.volume[u];
        for (const auto& [v, w] : graph.adjacency[u]) {
            if (u < v && labels[u] == labels[v]) internal += w;
        }
    }
    Integer score = 2 * twice_weight * internal;
    for (const Integer& v : volume) score -= v * v;
    return score;
}

mmlio::Table recommend(const std::vector<Segment>& segments,
                          const mmlio::Ints& is_best) {
    mmlio::Strings status(1, segments.empty() ? "no_eligible_partition" : "undefined_modularity"),
        infimum(1, mmlio::missing_string),
        minimum(1, mmlio::missing_string), witness(1, mmlio::missing_string);
    mmlio::Ints partition(1, mmlio::missing_int), witness_partition(1, mmlio::missing_int);
    mmlio::Reals approximate(1, mmlio::missing_real);
    for (const auto& s : segments) {
        if (is_best[s.id - 1] != 1) continue;
        Rational low(s.lower);
        Rational sample = low;
        if (s.left_closed) {
            status[0] = "minimum_attained";
            minimum[0] = s.lower;
            approximate[0] = low.convert_to<double>();
            partition[0] = s.id;
        } else {
            status[0] = "open_infimum";
            if (s.upper == "Inf") sample += 1;
            else sample = (low + Rational(s.upper)) / 2;
        }
        infimum[0] = s.lower;
        witness[0] = sample.str();
        witness_partition[0] = s.id;
        break;
    }
    return mmlio::Table::create(
        mmlio::fields["status"] = status, mmlio::fields["recommended_resolution"] = minimum,
        mmlio::fields["recommended_resolution_numeric"] = approximate,
        mmlio::fields["partition"] = partition, mmlio::fields["infimum"] = infimum,
        mmlio::fields["representative_resolution"] = witness,
        mmlio::fields["representative_partition"] = witness_partition);
}

Network build_graph(int n, mmlio::Ints i, mmlio::Ints j, mmlio::Ints type,
                    mmlio::Reals values, mmlio::Reals overlap, int k, Integer& total) {
    const auto encoding = encode_weights(values, overlap, k);
    Network graph(n);
    for (std::ptrdiff_t idx = 0; idx < i.size(); ++idx) {
        int u = i[idx] - 1, v = j[idx] - 1;
        const Integer& w = encoding.weights[type[idx] - 1];
        graph.add_edge(u, v, w);
        graph.volume[u] += w;
        graph.volume[v] += w;
        total += 2 * w;
    }
    return graph;
}

IntervalData scan_interval_legacy(const Network& graph, const Integer& total, Rational start,
                                  const std::optional<Rational>& limit, bool include_upper) {
    PartitionIndex ids;
    auto id_for = [&](Labels labels) {
        return ids.try_emplace(std::move(labels), static_cast<int>(ids.size()) + 1).first->second;
    };
    IntervalData block;
    Prefix previous;
    int previous_id = 0;
    bool previous_closed = false;
    for (;;) {
        poll_path_interrupt();
        const std::string here = start.str();
        auto exact_point_id = [&]() {
            Trace point(start, false, previous, total);
            return id_for(run(graph, point));
        };
        if (limit && start == *limit) {
            const int point_id = previous_closed ? previous_id : exact_point_id();
            append(block.segments, point_id, here, here, true, true);
            break;
        }

        Trace after(start, true, previous, total);
        Labels after_labels = run(graph, after);
        // Assign IDs in point-then-interval order, including when only the
        // exact point yields a third, distinct partition.
        int point_id;
        int id;
        if (previous_closed || !after.start_closed) {
            point_id = previous_closed ? previous_id : exact_point_id();
            id = id_for(std::move(after_labels));
        } else {
            id = id_for(std::move(after_labels));
            point_id = id;
        }
        append(block.segments, point_id, here, here, true, true);
        auto next = after.next();
        previous = after.take_prefix();
        previous_id = id;
        previous_closed = after.end_closed;
        // A right trace certifies the open interval up to the next crossing or the cut.
        if (limit && (!next || *next >= *limit)) {
            append(block.segments, id, here, limit->str(), false, false);
            if (!include_upper) break;
            if (!next || *next > *limit) previous_closed = true;
            start = *limit;
            continue;
        }
        append(block.segments, id, here, next ? next->str() : "Inf", false, false);
        if (!next) break;
        start = *next;
    }
    block.partitions = take_partitions(ids);
    block.numerators.reserve(block.partitions.size());
    for (const auto& labels : block.partitions) {
        poll_path_interrupt();
        block.numerators.push_back(classic_score(graph, labels, total));
    }
    return block;
}

#include "simple_branch.h"

#include "structural.h"
#include "cluster_cap.h"
#include "initial_ranges.h"

IntervalData scan_parallel(const StructuralPlan& plan, const std::vector<Rational>& starts,
                           const std::optional<Rational>& limit, bool include_upper,
                           int max_clusters, mml_branch_pool::Stats& stats) {
    std::vector<IntervalData> blocks(starts.size());
    auto evaluate = [&](std::size_t idx) {
        const bool last = idx + 1 == starts.size();
        auto end = last ? limit : std::optional<Rational>(starts[idx + 1]);
        blocks[idx] = eligible_partitions(plan.scan(starts[idx], end, last && include_upper), max_clusters);
    };
    if (stats.busy.size() == 1) {
        const auto start = mml_branch_pool::Clock::now();
        for (std::size_t i = 0; i < starts.size(); ++i) evaluate(i);
        stats.wall = stats.busy[0] = mml_branch_pool::seconds(mml_branch_pool::Clock::now() - start);
        stats.roots[0] = static_cast<double>(starts.size());
    } else {
        mml_branch_pool::Pool pool(stats);
        pool.run(starts.size(), evaluate);
    }
    return merge_intervals(std::move(blocks));
}

int simple_workers(const StructuralPlan& plan, const std::vector<Rational>& starts,
                   const std::optional<Rational>& limit, int workers) {
    if (limit && *limit == 0) return 1;
    const auto hardware = std::max(1u, std::thread::hardware_concurrency());
    std::size_t usable = std::min(static_cast<unsigned>(workers), hardware);
    if (!plan.can_branch()) usable = std::min(usable, starts.size());
    return static_cast<int>(usable);
}

mmlio::Table scheduler_metadata(const mml_branch_pool::Stats& stats) {
    const auto n = stats.busy.size();
    return mmlio::Table::create(mmlio::fields["mode"] = n == 0 ? "empty" : n == 1 ? "serial" : "dynamic_branches",
                              mmlio::fields["pool_wall_seconds"] = stats.wall,
                              mmlio::fields["worker_busy_seconds"] = stats.busy,
                              mmlio::fields["root_jobs"] = stats.roots,
                              mmlio::fields["branch_jobs"] = stats.branches);
}

mmlio::Table to_r(const IntervalData& path, const Integer& total, int n) {
    const std::size_t count = path.partitions.size();
    mmlio::Matrix membership(n, count);
    for (std::size_t idx = 0; idx < count; ++idx) {
        mmlio::poll();
        const auto& labels = path.partitions[idx];
        for (std::size_t u = 0; u < labels.size(); ++u) membership(u, idx) = labels[u] + 1;
    }
    mmlio::Strings exact(count, mmlio::missing_string);
    mmlio::Reals modularity(count, mmlio::missing_real);
    mmlio::Ints is_best(count, mmlio::missing_int);
    if (total > 0 && count != 0) {
        Integer den = total * total;
        Integer maximum = *std::max_element(path.numerators.begin(), path.numerators.end());
        for (std::size_t idx = 0; idx < count; ++idx) {
            Rational q(path.numerators[idx], den);
            exact[idx] = q.str();
            modularity[idx] = q.convert_to<double>();
            is_best[idx] = path.numerators[idx] == maximum;
        }
    }
    return mmlio::Table::create(
        mmlio::fields["membership"] = membership,
        mmlio::fields["scores"] = mmlio::Table::create(
            mmlio::fields["modularity"] = modularity, mmlio::fields["modularity_exact"] = exact,
            mmlio::fields["is_max"] = is_best),
        mmlio::fields["recommendation"] = recommend(path.segments, is_best),
        mmlio::fields["intervals"] = interval_frame(path.segments));
}
#include "seurat_output.h"
} // namespace

mmlio::Table resolution_ranges_cpp(mmlio::Strings split_points, std::string r_max) {
    auto limit = upper_limit(r_max);
    auto splits = interior_splits(split_points, limit);
    mmlio::Strings points(splits.size());
    for (std::size_t i = 0; i < splits.size(); ++i) points[i] = splits[i].str();
    return mmlio::Table::create(mmlio::fields["split_points"] = points,
                              mmlio::fields["r_max"] = limit ? limit->str() : std::string("Inf"));
}

mmlio::Table enumerate_interval_cpp(int n, mmlio::Ints i, mmlio::Ints j,
                                  mmlio::Ints type, mmlio::Reals values,
                                  mmlio::Reals overlap, int k, std::string lower,
                                  std::string upper, bool include_upper) {
    auto limit = upper_limit(upper);
    auto start = resolution(lower);
    if (limit && (*limit < start || (*limit == start && !include_upper))) {
        mmlio::fail("The resolution interval must be nonempty.");
    }
    Integer total = 0;
    auto graph = build_graph(n, i, j, type, values, overlap, k, total);
    const StructuralPlan plan(graph, total);
    const auto path = plan.scan(start, limit, include_upper);
    mmlio::Table result = to_r(path, total, n);
    result["search_plan"] = plan.metadata(path);
    return result;
}

mmlio::Table enumerate_parallel_cpp(int n, mmlio::Ints i, mmlio::Ints j,
                                  mmlio::Ints type, mmlio::Reals values,
                                  mmlio::Reals overlap, int k, mmlio::Strings split_points,
                                  std::string r_max, int workers) {
    auto limit = upper_limit(r_max);
    if (workers < 1) mmlio::fail("workers must be a positive integer.");
    Integer total = 0;
    auto graph = build_graph(n, i, j, type, values, overlap, k, total);
    const StructuralPlan plan(graph, total);
    const auto initial = initial_ranges(plan, split_points, limit, workers, false);
    const auto starts = initial.starts();
    mml_branch_pool::Stats stats(simple_workers(plan, starts, limit, workers));
    const auto path = scan_parallel(plan, starts, limit, limit.has_value(), 0, stats);
    mmlio::Table result = to_r(path, total, n);
    auto meta = plan.metadata(path);
    meta["initial_plan"] = initial.metadata();
    meta["scan_split_points"] = initial.cut_text();
    meta["scheduler"] = scheduler_metadata(stats);
    meta["effective_workers"] = static_cast<int>(stats.busy.size());
    result["search_plan"] = meta;
    return result;
}

mmlio::Table enumerate_capped_parallel_cpp(int n, mmlio::Ints i, mmlio::Ints j,
                                         mmlio::Ints type, mmlio::Reals values,
                                         mmlio::Reals overlap, int k,
                                         mmlio::Strings split_points, std::string r_max,
                                         int workers, int max_clusters, std::string task, std::string lower,
                                         bool closed, int parts) {
    if (workers < 1) mmlio::fail("workers must be a positive integer.");
    if (max_clusters < 0) mmlio::fail("max_clusters must be nonnegative.");
    const auto requested = upper_limit(r_max);
    const int cap = max_clusters >= n ? 0 : max_clusters;
    Integer total = 0;
    auto graph = build_graph(n, i, j, type, values, overlap, k, total);
    if (parts < 1 || parts > 65536 || (task!="full" && task!="plan" && task!="tile"))
        mmlio::fail("Invalid resolution task.");
    // The parent obtained a certified scan range from the planner. Each
    // tile keeps the original global graph and applies the same final filter.
    if (task=="tile") {
        const auto lo = resolution(lower);
        if (requested && (*requested<lo || (*requested==lo && !closed))) mmlio::fail("Invalid tile.");
        const StructuralPlan plan(graph,total);
        auto top=plan.singleton_tail();
        if (requested && *requested<top) top=*requested;
        const auto raw=std::max(1u,std::thread::hardware_concurrency());
        const int w=std::min<unsigned>(workers,raw);
        std::vector<Rational> starts{lo};
        if (top>lo) for (int j=1;j<w;++j) starts.push_back(lo+(top-lo)*j/w);
        const int used=simple_workers(plan,starts,requested,w);
        mml_branch_pool::Stats stats(used);
        auto path=scan_parallel(plan,starts,requested,closed&&requested.has_value(),cap,stats);
        auto result=to_r(path,total,n);
        auto meta=plan.metadata(path);
        meta["effective_workers"]=used;
        meta["scheduler"]=scheduler_metadata(stats);
        meta["scan_split_points"]=mmlio::Strings{};
        result["search_plan"]=meta;
        return result;
    }
    auto bound = edge_cluster_bound(graph, total, cap);
    const StructuralPlan plan(graph, total);
    const bool impossible = cap && plan.component_count() > static_cast<std::size_t>(cap);
    if (impossible) {
        // Cells from different connected components never share a group.
        bound = Rational(0);
    } else if (cap) {
        const Rational& singleton_tail = plan.singleton_tail();
        if (!bound || singleton_tail < *bound) bound = singleton_tail;
    }
    const bool cut = bound && (!requested || *bound <= *requested);
    const auto limit = cut ? bound : requested;
    const bool include_upper = !cut && requested.has_value();
    const auto initial = initial_ranges(plan, split_points, limit, workers, impossible);
    const auto starts = initial.starts();
    const int used = impossible ? 0 : simple_workers(plan, starts, limit, workers);
    mml_branch_pool::Stats stats(used);
    IntervalData path;
    if (!impossible && task=="full") path = scan_parallel(plan, starts, limit, include_upper, cap, stats);
    mmlio::Table result = to_r(path, total, n);
    auto meta = plan.metadata(path);
    meta["cluster_bound"] = bound ? bound->str() : std::string("Inf");
    mmlio::Strings scanned(1, mmlio::missing_string);
    if (!impossible) scanned[0] = limit ? limit->str() : std::string("Inf");
    meta["scan_r_max"] = scanned;
    meta["scan_upper_closed"] = include_upper;
    if(task=="plan") {
        std::set<Rational> cuts;
        auto top=plan.singleton_tail();
        if(limit && *limit<top)top=*limit;
        if(!impossible && top>0 && parts>1){
            std::size_t sampled=0;
            auto events=plan.sample_thresholds(top,sampled);
            std::sort(events.begin(),events.end());
            int q=events.empty()?0:(parts-1)*4/5;
            for(int j=1;j<=q;++j)cuts.insert(events[events.size()*j/(q+1)]);
            for(int j=1;j<parts-q;++j)cuts.insert(top*j/(parts-q));
            if(!limit || top<*limit)cuts.insert(top);
        }
        if (!initial.automatic) cuts.insert(initial.cuts.begin(),initial.cuts.end());
        mmlio::Strings candidates;
        for(const auto& t:cuts)if(t>0 && (!limit||t<*limit))candidates.push_back(t.str());
        meta["disk_cuts"]=candidates;
    }
    meta["scan_split_points"] = initial.cut_text();
    meta["initial_plan"] = initial.metadata();
    meta["effective_workers"] = used;
    meta["scheduler"] = scheduler_metadata(stats);
    result["search_plan"] = meta;
    return result;
}

mmlio::Table enumerate_path_cpp(int n, mmlio::Ints i, mmlio::Ints j,
                              mmlio::Ints type, mmlio::Reals values,
                              mmlio::Reals overlap, int k) {
    return enumerate_interval_cpp(n, i, j, type, values, overlap, k, "0", "Inf", false);
}

mmlio::Table seurat_results_cpp(int n, mmlio::Ints i, mmlio::Ints j,
                              mmlio::Ints type, mmlio::Reals values,
                              mmlio::Reals overlap, int k, mmlio::Matrix raw,
                              mmlio::Table intervals, bool group_singletons, int cap,
                              mmlio::Strings points, std::string r_max, int fxn,
                              mmlio::Sampler sample_tie) {
    Integer total = 0;
    auto graph = build_graph(n, i, j, type, values, overlap, k, total);
    SeuratQueries queries(points, intervals, n, upper_limit(r_max), fxn);
    std::map<int, int> tie_cache;
    PartitionIndex unique;
    IntervalData result;
    std::vector<int> final_ids(raw.ncol(), 0);
    for (int col = 0; col < raw.ncol(); ++col) {
        mmlio::poll();
        Labels labels(n);
        for (int u = 0; u < n; ++u) labels[u] = raw(u, col) - 1;
        auto native = grouped_seurat_labels(std::move(labels), graph, group_singletons,
                                            sample_tie, tie_cache);
        Labels canonical(n), map(n + 1, -1);
        int groups = 0;
        for (int u = 0; u < n; ++u) {
            int& label = map[native[u]];
            if (label < 0) label = groups++;
            canonical[u] = label;
        }
        if (!cap || groups <= cap) {
            auto item = unique.try_emplace(std::move(canonical), static_cast<int>(unique.size()) + 1);
            final_ids[col] = item.first->second;
            if (item.second) result.numerators.push_back(classic_score(graph, item.first->first, total));
        }
        auto found = queries.columns.find(col + 1);
        if (found != queries.columns.end()) {
            for (int q : found->second) {
                if (final_ids[col] == 0) { queries.status[q] = "filtered_max_clusters"; continue; }
                queries.final[q] = final_ids[col];
                queries.status[q] = "ok";
                for (int u = 0; u < n; ++u) queries.idents(u, q) = native[u];
            }
        }
    }
    result.partitions = take_partitions(unique);
    mmlio::Ints ids = intervals.get<mmlio::Ints>("partition");
    mmlio::Strings lo = intervals.get<mmlio::Strings>("lower"), hi = intervals.get<mmlio::Strings>("upper");
    mmlio::Ints lc = intervals.get<mmlio::Ints>("lower_closed"), hc = intervals.get<mmlio::Ints>("upper_closed");
    for (std::ptrdiff_t s = 0; s < ids.size(); ++s) {
        int id = final_ids[ids[s] - 1];
        if (id) append(result.segments, id, static_cast<std::string>(lo[s]), static_cast<std::string>(hi[s]), lc[s], hc[s]);
    }
    auto answer = to_r(result, total, n);
    answer["queries"] = mmlio::Table::create(
        mmlio::fields["resolution"] = queries.text, mmlio::fields["status"] = queries.status,
        mmlio::fields["raw_partition"] = queries.raw, mmlio::fields["partition"] = queries.final);
    answer["query_idents"] = queries.idents;
    return answer;
}

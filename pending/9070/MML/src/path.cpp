#include <unordered_map>
#include <Rcpp.h>
#include "interval_threads.h"
#include "branch_pool.h"
#include "path_common.h"
#if defined(__SIZEOF_INT128__)
#include "bin64.h"
#endif
#include <boost/multiprecision/cpp_int.hpp>
#include <algorithm>
#include <array>
#include <stdexcept>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <type_traits>
#include <map>
#include <deque>
#include <memory>
#include <mutex>
#include <numeric>
#include <optional>
#include <limits>
#include <set>
#include <vector>

namespace {
using namespace mml_path_common;
#include "flat_graph.h"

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
        if (auto* obs=mml_eng::current) {
            auto& w=obs->words;
            if ((w[mml_eng::legacy_comparisons]++ & 1023u)==0) {
                mml_eng::Word bits=(volumes!=0 && scaled_degree>0) ?
                    1+boost::multiprecision::msb(scaled_degree) : 0;
                if (links!=0) bits=std::max<mml_eng::Word>(bits,1+boost::multiprecision::msb(den));
                ++w[mml_eng::legacy_width_samples]; w[mml_eng::legacy_proven_wide]+=(bits>64);
                mml_eng::example(6,bits,-1);
            }
        }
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
            if (mml_eng::current) {
                mml_eng::position(u+1,n);
                if (!(u & 255)) mml_eng::tick();
            }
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
    std::map<std::pair<int,int>, Integer> cross;
    for (int u = 0; u < static_cast<int>(group.size()); ++u) {
        coarse.volume[group[u]] += g.volume[u];
        for (const auto& [v, w] : g.adjacency[u]) {
            if (u < v && group[u] != group[v])
                cross[std::minmax(group[u],group[v])] += w;
        }
    }
    for (auto& item : cross) {
        auto [u, v] = item.first;
        coarse.weights->sums.push_back(std::move(item.second));
        const Integer* w = &coarse.weights->sums.back();
        // Lexicographic (u,v) visits the neighbors of each endpoint in order.
        coarse.adjacency[u].append(v,w);
        coarse.adjacency[v].append(u,w);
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

Rcpp::DataFrame recommend(const std::vector<Segment>& segments,
                          const Rcpp::LogicalVector& is_best) {
    Rcpp::CharacterVector status(1, segments.empty() ? "no_eligible_partition" : "undefined_modularity"),
        infimum(1, NA_STRING),
        minimum(1, NA_STRING), witness(1, NA_STRING);
    Rcpp::IntegerVector partition(1, NA_INTEGER), witness_partition(1, NA_INTEGER);
    Rcpp::NumericVector approximate(1, NA_REAL);
    for (const auto& s : segments) {
        if (is_best[s.id - 1] != TRUE) continue;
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
    return Rcpp::DataFrame::create(
        Rcpp::_["status"] = status, Rcpp::_["recommended_resolution"] = minimum,
        Rcpp::_["recommended_resolution_numeric"] = approximate,
        Rcpp::_["partition"] = partition, Rcpp::_["infimum"] = infimum,
        Rcpp::_["representative_resolution"] = witness,
        Rcpp::_["representative_partition"] = witness_partition);
}

Network build_graph(int n, Rcpp::IntegerVector i, Rcpp::IntegerVector j, Rcpp::IntegerVector type,
                    Rcpp::NumericVector values, Rcpp::NumericVector overlap, int k, Integer& total) {
    mml_eng::set_phase(mml_eng::graph_build);
    if (n < 1 || i.size() != j.size() || i.size() != type.size() ||
        k < 0 || (k > 0 && overlap.size() != values.size()))
        throw std::invalid_argument("Invalid graph dimensions or weight table.");
    auto encoding = encode_weights(values, overlap, k);
    Network graph(n);
    graph.weights->primary = std::move(encoding.weights);
    std::vector<std::size_t> lengths(n);
    for (R_xlen_t p=0; p<i.size(); ++p) {
        if (!(p & 65535)) poll_path_interrupt();
        if (i[p]<1 || i[p]>n || j[p]<1 || j[p]>n || type[p]<1 ||
            static_cast<std::size_t>(type[p])>graph.weights->primary.size())
            throw std::invalid_argument("Cell and edge-type indices must be one-based and inside the supplied tables.");
        for (int v : {i[p] - 1, j[p] - 1}) {
            if (lengths[v] == graph.adjacency[v].entries.max_size())
                throw std::length_error("Too many entries in a graph row.");
            ++lengths[v];
        }
    }
    for (int u=0; u<n; ++u) graph.adjacency[u].entries.reserve(lengths[u]);
    for (R_xlen_t p=0; p<i.size(); ++p) {
        if (!(p & 65535)) poll_path_interrupt();
        if (mml_eng::current && !(p & 16383)) {
            mml_eng::position(p + 1, i.size());
            mml_eng::tick();
        }
        const int u = i[p]-1, v = j[p]-1;
        const Integer& weight = graph.weights->primary[type[p]-1];
        if (u==v) graph.weights->input_has_diagonal=true;
        graph.adjacency[u].append(v, &weight);
        graph.adjacency[v].append(u, &weight);
        graph.volume[u] += weight;
        graph.volume[v] += weight;
    }
    for (auto& row: graph.adjacency) row.seal(*graph.weights);
    for (const Integer& degree : graph.volume) total += degree;
    return graph;
}

IntervalData scan_interval_legacy(const Network& graph, const Integer& total, Rational start,
                                  const std::optional<Rational>& limit, bool include_upper) {
    mml_eng::Stage stage(mml_eng::legacy_replay);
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
        mml_eng::add(mml_eng::legacy_points);
        if (mml_eng::current) { mml_eng::bounds(here,limit ? limit->str() : "Inf"); mml_eng::tick(); }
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
        mml_eng::WorkLocation trace_root({idx+1,0});
        mml_eng::add(mml_eng::roots_started);
        const bool last = idx + 1 == starts.size();
        auto end = last ? limit : std::optional<Rational>(starts[idx + 1]);
        if (mml_eng::current) mml_eng::bounds(starts[idx].str(),end ? end->str() : "Inf");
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
    mml_eng::set_phase(mml_eng::merge);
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

Rcpp::List scheduler_metadata(const mml_branch_pool::Stats& stats) {
    const auto n = stats.busy.size();
    return Rcpp::List::create(Rcpp::_["mode"] = n == 0 ? "empty" : n == 1 ? "serial" : "dynamic_branches",
                              Rcpp::_["pool_wall_seconds"] = stats.wall,
                              Rcpp::_["worker_busy_seconds"] = stats.busy,
                              Rcpp::_["root_jobs"] = stats.roots,
                              Rcpp::_["branch_jobs"] = stats.branches);
}

Rcpp::List to_r(IntervalData& path, const Integer& total, int n, bool as_columns = false) {
    const std::size_t count = path.partitions.size();
    Rcpp::IntegerMatrix matrix(n, as_columns ? 0 : count);
    Rcpp::List columns(as_columns ? count : 0);
    Rcpp::IntegerVector cluster_counts(as_columns ? count : 0);
    for (std::size_t idx = 0; idx < count; ++idx) {
        Rcpp::checkUserInterrupt();
        auto labels = std::move(path.partitions[idx]);
        if (as_columns) {
            Rcpp::IntegerVector column = Rcpp::no_init(n);
            int clusters = 0;
            for (std::size_t u = 0; u < labels.size(); ++u) {
                const int id = labels[u] + 1;
                column[u] = id;
                if (id > clusters) clusters = id;
            }
            columns[idx] = column;
            cluster_counts[idx] = clusters;
        } else {
            for (std::size_t u = 0; u < labels.size(); ++u) matrix(u, idx) = labels[u] + 1;
        }
    }
    Rcpp::CharacterVector exact(count, NA_STRING);
    Rcpp::NumericVector modularity(count, NA_REAL);
    Rcpp::LogicalVector is_best(count, NA_LOGICAL);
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
    Rcpp::List result = Rcpp::List::create(
        Rcpp::_["membership"] = as_columns ? static_cast<SEXP>(columns) : static_cast<SEXP>(matrix),
        Rcpp::_["scores"] = Rcpp::DataFrame::create(
            Rcpp::_["modularity"] = modularity, Rcpp::_["modularity_exact"] = exact,
            Rcpp::_["is_max"] = is_best),
        Rcpp::_["recommendation"] = recommend(path.segments, is_best),
        Rcpp::_["intervals"] = interval_frame(path.segments));
    if (as_columns) result["cluster_counts"] = cluster_counts;
    return result;
}
#include "seurat_output.h"
} // namespace

// [[Rcpp::export(rng = false)]]
Rcpp::List resolution_ranges_cpp(Rcpp::CharacterVector split_points, std::string r_max) {
    auto limit = upper_limit(r_max);
    auto splits = interior_splits(split_points, limit);
    Rcpp::CharacterVector points(splits.size());
    for (std::size_t i = 0; i < splits.size(); ++i) points[i] = splits[i].str();
    return Rcpp::List::create(Rcpp::_["split_points"] = points,
                              Rcpp::_["r_max"] = limit ? limit->str() : std::string("Inf"));
}

// [[Rcpp::export(rng = false)]]
Rcpp::List enumerate_interval_cpp(int n, Rcpp::IntegerVector i, Rcpp::IntegerVector j,
                                  Rcpp::IntegerVector type, Rcpp::NumericVector values,
                                  Rcpp::NumericVector overlap, int k, std::string lower,
                                  std::string upper, bool include_upper) {
    mml_eng::Recorder diagnostics;
    auto limit = upper_limit(upper);
    auto start = resolution(lower);
    if (limit && (*limit < start || (*limit == start && !include_upper))) {
        Rcpp::stop("The resolution interval must be nonempty.");
    }
    Integer total = 0;
    auto graph = build_graph(n, i, j, type, values, overlap, k, total);
    mml_eng::position(0,0);
    mml_eng::set_phase(mml_eng::plan);
    StructuralPlan plan(graph, total);
    auto path = plan.scan(start, limit, include_upper);
    auto meta = plan.metadata(path);
    plan.release_scan_storage();
    mml_eng::set_phase(mml_eng::output);
    Rcpp::List result = to_r(path, total, n);
    result["search_plan"] = meta;
    return result;
}

// [[Rcpp::export(rng = false)]]
Rcpp::List enumerate_parallel_cpp(int n, Rcpp::IntegerVector i, Rcpp::IntegerVector j,
                                  Rcpp::IntegerVector type, Rcpp::NumericVector values,
                                  Rcpp::NumericVector overlap, int k, Rcpp::CharacterVector split_points,
                                  std::string r_max, int workers) {
    mml_eng::Recorder diagnostics;
    auto limit = upper_limit(r_max);
    if (workers < 1) Rcpp::stop("workers must be a positive integer.");
    Integer total = 0;
    auto graph = build_graph(n, i, j, type, values, overlap, k, total);
    mml_eng::position(0,0);
    mml_eng::set_phase(mml_eng::plan);
    StructuralPlan plan(graph, total);
    mml_eng::set_phase(mml_eng::initial_ranges);
    const auto initial = initial_ranges(plan, split_points, limit, workers, false);
    const auto starts = initial.starts();
    mml_branch_pool::Stats stats(simple_workers(plan, starts, limit, workers));
    auto path = scan_parallel(plan, starts, limit, limit.has_value(), 0, stats);
    auto meta = plan.metadata(path);
    plan.release_scan_storage();
    mml_eng::set_phase(mml_eng::output);
    Rcpp::List result = to_r(path, total, n);
    meta["initial_plan"] = initial.metadata();
    meta["scan_split_points"] = initial.cut_text();
    meta["scheduler"] = scheduler_metadata(stats);
    meta["effective_workers"] = static_cast<int>(stats.busy.size());
    result["search_plan"] = meta;
    return result;
}

static Rcpp::List enumerate_capped_parallel(int n, Rcpp::IntegerVector i, Rcpp::IntegerVector j,
                                         Rcpp::IntegerVector type, Rcpp::NumericVector values,
                                         Rcpp::NumericVector overlap, int k,
                                         Rcpp::CharacterVector split_points, std::string r_max,
                                         int workers, int max_clusters, bool as_columns) {
    mml_eng::Recorder diagnostics;
    if (workers < 1) Rcpp::stop("workers must be a positive integer.");
    if (max_clusters < 0) Rcpp::stop("max_clusters must be nonnegative.");
    const auto requested = upper_limit(r_max);
    const int cap = max_clusters >= n ? 0 : max_clusters;
    Integer total = 0;
    auto graph = build_graph(n, i, j, type, values, overlap, k, total);
    mml_eng::set_phase(mml_eng::cap_bound);
    auto bound = edge_cluster_bound(graph, total, cap);
    mml_eng::position(0,0);
    mml_eng::set_phase(mml_eng::plan);
    StructuralPlan plan(graph, total);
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
    mml_eng::set_phase(mml_eng::initial_ranges);
    const auto initial = initial_ranges(plan, split_points, limit, workers, impossible);
    const auto starts = initial.starts();
    const int used = impossible ? 0 : simple_workers(plan, starts, limit, workers);
    mml_branch_pool::Stats stats(used);
    IntervalData path;
    if (!impossible) path = scan_parallel(plan, starts, limit, include_upper, cap, stats);
    auto meta = plan.metadata(path);
    plan.release_scan_storage();
    mml_eng::set_phase(mml_eng::output);
    Rcpp::List result = to_r(path, total, n, as_columns);
    meta["cluster_bound"] = bound ? bound->str() : std::string("Inf");
    Rcpp::CharacterVector scanned(1, NA_STRING);
    if (!impossible) scanned[0] = limit ? limit->str() : std::string("Inf");
    meta["scan_r_max"] = scanned;
    meta["scan_upper_closed"] = include_upper;
    meta["scan_split_points"] = initial.cut_text();
    meta["initial_plan"] = initial.metadata();
    meta["effective_workers"] = used;
    meta["scheduler"] = scheduler_metadata(stats);
    result["search_plan"] = meta;
    return result;
}

// [[Rcpp::export(rng = false)]]
Rcpp::List enumerate_capped_parallel_cpp(int n, Rcpp::IntegerVector i, Rcpp::IntegerVector j,
                                         Rcpp::IntegerVector type, Rcpp::NumericVector values,
                                         Rcpp::NumericVector overlap, int k,
                                         Rcpp::CharacterVector split_points, std::string r_max,
                                         int workers, int max_clusters) {
    return enumerate_capped_parallel(n, i, j, type, values, overlap, k, split_points, r_max,
                                     workers, max_clusters, false);
}

// The Seurat object stores a data frame. Construct its final integer columns
// directly while releasing each native vector as soon as it is converted.
// [[Rcpp::export(rng = false)]]
Rcpp::List enumerate_capped_columns_cpp(int n, Rcpp::IntegerVector i, Rcpp::IntegerVector j,
                                        Rcpp::IntegerVector type, Rcpp::NumericVector values,
                                        Rcpp::NumericVector overlap, int k,
                                        Rcpp::CharacterVector split_points, std::string r_max,
                                        int workers, int max_clusters) {
    return enumerate_capped_parallel(n, i, j, type, values, overlap, k, split_points, r_max,
                                     workers, max_clusters, true);
}

// [[Rcpp::export(rng = false)]]
Rcpp::List enumerate_path_cpp(int n, Rcpp::IntegerVector i, Rcpp::IntegerVector j,
                              Rcpp::IntegerVector type, Rcpp::NumericVector values,
                              Rcpp::NumericVector overlap, int k) {
    return enumerate_interval_cpp(n, i, j, type, values, overlap, k, "0", "Inf", false);
}

// [[Rcpp::export(rng = false)]]
Rcpp::List seurat_results_cpp(int n, Rcpp::IntegerVector i, Rcpp::IntegerVector j,
                              Rcpp::IntegerVector type, Rcpp::NumericVector values,
                              Rcpp::NumericVector overlap, int k, Rcpp::IntegerMatrix raw,
                              Rcpp::DataFrame intervals, bool group_singletons, int cap,
                              Rcpp::CharacterVector points, std::string r_max, int fxn,
                              Rcpp::Function sample_tie) {
    Integer total = 0;
    auto graph = build_graph(n, i, j, type, values, overlap, k, total);
    SeuratQueries queries(points, intervals, n, upper_limit(r_max), fxn);
    std::map<int, int> tie_cache;
    PartitionIndex unique;
    IntervalData result;
    std::vector<int> final_ids(raw.ncol(), 0);
    for (int col = 0; col < raw.ncol(); ++col) {
        Rcpp::checkUserInterrupt();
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
    Rcpp::IntegerVector ids = intervals["partition"];
    Rcpp::CharacterVector lo = intervals["lower"], hi = intervals["upper"];
    Rcpp::LogicalVector lc = intervals["lower_closed"], hc = intervals["upper_closed"];
    for (R_xlen_t s = 0; s < ids.size(); ++s) {
        int id = final_ids[ids[s] - 1];
        if (id) append(result.segments, id, Rcpp::as<std::string>(lo[s]), Rcpp::as<std::string>(hi[s]), lc[s], hc[s]);
    }
    auto answer = to_r(result, total, n);
    answer["queries"] = Rcpp::DataFrame::create(
        Rcpp::_["resolution"] = queries.text, Rcpp::_["status"] = queries.status,
        Rcpp::_["raw_partition"] = queries.raw, Rcpp::_["partition"] = queries.final);
    answer["query_idents"] = queries.idents;
    return answer;
}

namespace {
#include "continuous.h"
using cc70::Wall;
double cc_s(Wall::time_point t){return std::chrono::duration<double>(Wall::now()-t).count();}
struct CCResult{ IntervalData path;cc70::Stat stat; std::vector<cc70::TraceRec> trace;std::vector<cc70::UseRec> uses;std::map<int,std::array<cc70::U,4>> service;std::map<int,double> making,checking;int charts=0;std::string fail;double elapsed=0;};
Rcpp::List cc_native(Rcpp::List g,std::string lo,std::string hi,bool close,Rcpp::List o){
  auto get=[&](const char* k,int def){return o.containsElementNamed(k)?Rcpp::as<int>(o[k]):def;};
  cc70::Config c;
#define CC_OPT(k) c.k=get(#k,c.k);
  CC_OPT(band) CC_OPT(rich_nodes) CC_OPT(checkpoint) CC_OPT(rows) CC_OPT(blocks) CC_OPT(coarse) CC_OPT(chunk) CC_OPT(audit) CC_OPT(ledger) CC_OPT(visits) CC_OPT(entries) CC_OPT(charts)
#undef CC_OPT
  int workers=get("workers",1),enable=get("enabled",1);
  if(c.rich_nodes<0||c.chunk<=0||c.entries<=0||c.visits<=0||c.charts<=0||workers<=0)Rcpp::stop("Positive resource and chunk settings required.");
  auto l=resolution(lo);auto h=upper_limit(hi);
  if(l<0||(h&&(*h<l||(*h==l&&!close))))Rcpp::stop("Invalid window.");
  if(!h)close=false;
  std::vector<Rational> cuts{l};if(o.containsElementNamed("cuts")){auto v=Rcpp::as<Rcpp::CharacterVector>(o["cuts"]);for(auto x:v){auto p=resolution(Rcpp::as<std::string>(x));if(p<=cuts.back()||(h&&p>=*h))Rcpp::stop("Cuts must be ordered and interior.");cuts.push_back(p);}}
  auto t0=Wall::now();int n=g["n"];Integer total=0;auto graph=build_graph(n,g["i"],g["j"],g.containsElementNamed("type")?g["type"]:g["types"],g["values"],g["overlap"],g["k"],total);
  double graphsec=cc_s(t0);auto tw=Wall::now();
  auto parts=map_intervals(cuts.size(),workers,[&](size_t i){CCResult z;auto t=Wall::now();
    if(!enable||!total||graph.weights->input_has_diagonal){z.fail=!enable?"disabled":(!total?"zero_total":"diagonal");return z;}
    cc70::Dom d;d.lo=cc70::Fr(cuts[i]);bool last=i+1==cuts.size();d.hi=last?(h?cc70::Fr(*h):cc70::Fr::inf()):cc70::Fr(cuts[i+1]);d.hc=last&&close;
    try{cc70::Engine e(graph,total,c);
     try{z.path=e.scan(d);}catch(const cc70::Limit&){z.fail="work_or_storage_budget";}catch(const std::logic_error& ex){z.fail=std::string("certificate_guard:")+ex.what();}
     z.stat=std::move(e.stat);z.charts=e.chart;if(z.fail.empty()){z.trace=std::move(e.trace);z.uses=std::move(e.uses);z.service=std::move(e.services);z.making=std::move(e.making);z.checking=std::move(e.checking);}
    }catch(const std::bad_alloc&){z.fail="allocation";}
    z.elapsed=cc_s(t);return z;});
  double poolwall=cc_s(tw),fb=0;std::string fail;Rcpp::List shards(parts.size());
  for(size_t i=0;i<parts.size();++i){auto&z=parts[i];if(!z.fail.empty())fail=z.fail;
   Rcpp::List tr(z.trace.size()),us(z.uses.size()),sv(z.service.size());int j=0;
   for(auto&a:z.trace)tr[j++]=Rcpp::List::create(Rcpp::_["lo"]=a.l,Rcpp::_["hi"]=a.h,Rcpp::_["lc"]=a.lc,Rcpp::_["hc"]=a.hc,Rcpp::_["action"]=a.actions,Rcpp::_["mode"]=a.mode,Rcpp::_["rounds"]=a.ends,Rcpp::_["levels"]=a.levels);
   j=0;for(auto&a:z.uses)us[j++]=Rcpp::List::create(a.id,a.branch,a.mode,a.lo,a.hi,a.lc,a.hc,(double)a.start,(double)a.n);
   j=0;for(auto&v:z.service){auto&a=v.second;sv[j++]=Rcpp::NumericVector::create(v.first,a[0],a[1],a[2],a[3],z.making[v.first],z.checking[v.first]);}
   std::vector<std::string> names={"make","verify","failed_verify","upgrade","block_apply","state_update","contraction","score","output","select","setup","wait"};
   Rcpp::NumericVector times(z.stat.t,z.stat.t+cc70::NST);times.names()=Rcpp::wrap(names);Rcpp::List counts;
   for(auto&k:z.stat.count)counts[k.first]=(double)k.second;
   shards[i]=Rcpp::List::create(Rcpp::_["charts"]=z.charts,Rcpp::_["wall"]=z.elapsed,Rcpp::_["seconds"]=times,Rcpp::_["counts"]=counts,Rcpp::_["trace"]=tr,Rcpp::_["uses"]=us,Rcpp::_["services"]=sv,Rcpp::_["fallback"]=z.fail);
  }
  IntervalData p;auto ts=Wall::now();
  if(!fail.empty()){parts.clear();StructuralPlan plan(graph,total);p=plan.scan_stable(l,h,close);fb=cc_s(ts);}
  else {std::vector<IntervalData> ps;for(auto&z:parts)ps.push_back(std::move(z.path));p=ps.size()==1?std::move(ps[0]):merge_intervals(std::move(ps));}
  double merge=fail.empty()?cc_s(ts):0;auto to=Wall::now();auto ans=to_r(p,total,n);
  double output=cc_s(to);return Rcpp::List::create(Rcpp::_["path"]=ans,Rcpp::_["shards"]=shards,Rcpp::_["fallback"]=fail,Rcpp::_["build_s"]=graphsec,Rcpp::_["pool_s"]=poolwall,Rcpp::_["merge_s"]=merge,Rcpp::_["output_s"]=output,Rcpp::_["fallback_s"]=fb,Rcpp::_["wall_s"]=cc_s(t0));
}
}
RcppExport SEXP mml_continuous_scan(SEXP g,SEXP l,SEXP h,SEXP close,SEXP opt){BEGIN_RCPP
return cc_native(Rcpp::List(g),Rcpp::as<std::string>(l),Rcpp::as<std::string>(h),Rcpp::as<bool>(close),Rcpp::List(opt));
END_RCPP}


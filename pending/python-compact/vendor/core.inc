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

Network build_graph(int n, ArrayView<int> i, ArrayView<int> j, ArrayView<int> type,
                    Rcpp::NumericVector values, Rcpp::NumericVector overlap, int k, Integer& total) {
    mml_eng::set_phase(mml_eng::graph_build);
    auto encoding = encode_weights(values, overlap, k);
    Network graph(n);
    graph.weights->primary = std::move(encoding.weights);
    std::vector<std::size_t> lengths(n);
    for (R_xlen_t p=0; p<i.size(); ++p) {
        if (!(p & 65535)) poll_path_interrupt();
        if (i[p]<1 || j[p]>n || i[p]>=j[p] || type[p]<1 ||
            static_cast<std::size_t>(type[p])>graph.weights->primary.size())
            throw std::invalid_argument("Expected an upper triangle of one-based cell and edge-type indices.");
        ++lengths[i[p]-1]; ++lengths[j[p]-1];
    }
    for (int u=0; u<n; ++u) graph.adjacency[u].entries.reserve(lengths[u]);
    for (R_xlen_t p=0; p<i.size(); ++p) {
        if (!(p & 65535)) poll_path_interrupt();
        const int u = i[p]-1, v = j[p]-1;
        const Integer& weight = graph.weights->primary[type[p]-1];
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


} // anonymous namespace

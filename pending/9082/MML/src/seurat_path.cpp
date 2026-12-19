#include "interval_threads.h"
#include "path_common.h"
#include "seurat_optimizer.h"
#include "leiden_optimizer.h"
#include <cstdint>
#include <tuple>
#include <type_traits>

namespace {
using namespace mml_path_common;

struct Window {
    Rational lo; bool closed;
    static inline thread_local Window* selected=nullptr;
    Window(const std::string& s,bool c):lo(resolution(s)),closed(c){selected=this;}
    ~Window(){selected=nullptr;}
};
struct ScanResult {
    IntervalData path;
    mml_s55::ReuseStats counters;
    std::uint64_t exact_runs = 0;
    std::uint64_t right_runs = 0;
    std::uint64_t excluded_traces = 0;
};

struct CapPlan {
    int cap=0;
    bool merge=true;
    bool fast=false;
    bool automatic=false;
    std::vector<mml_s55::Exclusion> gaps;
};

// Each trace uses the same seed and replays the full set of starts. Thus a
// winning-start switch is a boundary even when no start changes its partition.
template <typename Optimizer>
ScanResult scan(Optimizer& optimizer, Rational current,
                const std::optional<Rational>& upper, bool include_upper) {
    ScanResult result;
    PartitionIndex index;
    auto identify = [&](Labels labels) {
        if (index.size() >= static_cast<std::size_t>(std::numeric_limits<int>::max())) {
            throw std::overflow_error("Too many distinct Seurat optimizer results for an R matrix");
        }
        auto it=index.try_emplace(std::move(labels),static_cast<int>(index.size())+1);
        if(it.second)mml_budget::retained(it.first->first.size());
        return it.first->second;
    };
    auto at_point = [&]() {
        mml_s55::Trace point(current, false);
        ++result.exact_runs;
        return identify(optimizer.run(point));
    };

    for (;;) {
        poll_path_interrupt();
        const std::string here = current.str();
        if (upper && current == *upper) {
            if (include_upper) append(result.path.segments, at_point(), here, here, true, true);
            break;
        }

        mml_s55::Trace right(current, true);
        ++result.right_runs;
        Labels right_labels = optimizer.run(right);
        // IDs follow the order of first appearance: isolated point first,
        // then the open interval following it.
        const int exact_id = right.differs_at_start ? at_point() : 0;
        const int open_id = identify(std::move(right_labels));
        append(result.path.segments, exact_id ? exact_id : open_id, here, here, true, true);

        const auto next = right.next();
        if (upper && (!next || *upper <= *next)) {
            const bool stable_at_end = !next || *upper < *next;
            append(result.path.segments, open_id, here, upper->str(), false,
                   include_upper && stable_at_end);
            if (include_upper && !stable_at_end) {
                current = *upper;
                append(result.path.segments, at_point(), upper->str(), upper->str(), true, true);
            }
            break;
        }
        append(result.path.segments, open_id, here, next ? next->str() : "Inf", false, false);
        if (!next) break;
        current = *next;
    }
    result.path.partitions = take_partitions(index);
    return result;
}
template <typename Optimizer>
Rcpp::List scan_intervals(const Optimizer& optimizer, int n, Rcpp::CharacterVector split_points,
                          const std::optional<Rational>& limit, int workers, const char* mode,
                          const CapPlan& plan = {}) {
    auto starts = interior_splits(split_points, limit);
    if (plan.automatic && workers>1 && (!limit || *limit>0)) {
        // The existing interval queue dispatches these in increasing order.
        // Quadratic spacing gives more jobs near the expensive low-r end.
        const int parts=std::min(256,std::min(64,workers)*4);
        const Rational span=limit ? *limit : Rational(4);
        for (int i=1;i<parts;++i) starts.push_back(span*(i*i)/(parts*parts));
        if (!limit) for(int i=1;i<=std::min(19,workers)+1;++i)
            starts.emplace_back(Integer(1)<<(i+1));
    }
    // A cap boundary at the requested upper limit creates a separate
    // point task. It need not have the same owner as its left limit.
    for (const auto& gap : plan.gaps) {
        if (gap.lower > 0) starts.push_back(gap.lower);
        if (gap.upper && (!limit || *gap.upper <= *limit)) starts.push_back(*gap.upper);
    }
    if (!plan.gaps.empty() || plan.automatic) {
        std::sort(starts.begin(),starts.end());
        starts.erase(std::unique(starts.begin(),starts.end()),starts.end());
    }
    auto* gate=Window::selected;
    const Rational low=gate ? gate->lo : Rational(0);
    const bool final_closed=limit.has_value() && (!gate || gate->closed);
    if(gate){
        if(limit && (*limit<low || (*limit==low && !final_closed)))Rcpp::stop("Invalid memory window.");
        starts.erase(std::remove_if(starts.begin(),starts.end(),[&](const Rational& x){
            return x<=low || (limit && (x>*limit || (x==*limit && !final_closed)));
        }),starts.end());
    }
    Rcpp::CharacterVector splits(starts.size());
    for (std::size_t s = 0; s < starts.size(); ++s) splits[s] = starts[s].str();
    starts.insert(starts.begin(),low);
    const int used = static_cast<int>(std::min<std::size_t>(workers, starts.size()));
    auto scanned = map_intervals(starts.size(), used, [&](std::size_t s) {
        const bool last = s + 1 == starts.size();
        const auto end = last ? limit : std::optional<Rational>(starts[s+1]);
        if constexpr (!std::is_same_v<Optimizer, mml_leiden::Optimizer>) {
            auto it = std::upper_bound(plan.gaps.begin(),plan.gaps.end(),starts[s],
                [](const Rational& point,const mml_s55::Exclusion& gap){return point<gap.lower;});
            if (it != plan.gaps.begin()) {
                const auto& gap = *std::prev(it);
                if (!gap.upper || starts[s] < *gap.upper) {
                    ScanResult omitted;
                    omitted.path.partitions.push_back(Labels(n,-1));
                    append(omitted.path.segments,1,starts[s].str(),end ? end->str() : "Inf",
                           true,last && final_closed);
                    return omitted;
                }
            }
            typename Optimizer::Runner runner(optimizer,plan.cap,plan.merge,plan.fast);
            auto result = scan(runner, starts[s], end, last && final_closed);
            result.excluded_traces = runner.excluded_traces;
            result.counters = runner.stats;
            return result;
        } else {
            return scan(optimizer, starts[s], end, last && final_closed);
        }
    });

    std::vector<IntervalData> blocks;
    blocks.reserve(scanned.size());
    std::uint64_t exact_runs = 0, right_runs = 0, excluded_traces = 0;
    mml_s55::ReuseStats counts;
    for (auto& part : scanned) {
        counts+=part.counters;
        exact_runs += part.exact_runs;
        right_runs += part.right_runs;
        excluded_traces += part.excluded_traces;
        blocks.push_back(std::move(part.path));
    }
    auto path = merge_intervals(std::move(blocks));
    Rcpp::IntegerMatrix membership(n, path.partitions.size());
    for (std::size_t p = 0; p < path.partitions.size(); ++p) {
        poll_path_interrupt();
        for (int u = 0; u < n; ++u) membership(u, p) = path.partitions[p][u] + 1;
    }
    auto answer = Rcpp::List::create(
        Rcpp::_["membership"] = membership,
        Rcpp::_["intervals"] = interval_frame(path.segments),
        Rcpp::_["search_plan"] = Rcpp::List::create(
            Rcpp::_["mode"] = mode,
            Rcpp::_["scan_r_max"] = limit ? limit->str() : std::string("Inf"),
            Rcpp::_["scan_upper_closed"] = final_closed,
            Rcpp::_["scan_split_points"] = splits,
            Rcpp::_["effective_workers"] = used,
            Rcpp::_["exact_point_runs"] = static_cast<double>(exact_runs),
            Rcpp::_["right_limit_runs"] = static_cast<double>(right_runs)));
    if constexpr (!std::is_same_v<Optimizer, mml_leiden::Optimizer>) {
        Rcpp::List search = answer["search_plan"];
        search["compact_weights"] = std::is_same_v<Optimizer,mml_s55::CompactOptimizer>;
        search["filtered_traces"] = static_cast<double>(excluded_traces);
        search["accelerated"] = plan.fast;
        if (plan.fast) {
            Rcpp::List stats=Rcpp::List::create(
                Rcpp::_["hits"]=static_cast<double>(counts.hits),
                Rcpp::_["starts"]=static_cast<double>(counts.starts),
                Rcpp::_["closed_hits"]=static_cast<double>(counts.closed_hits),
                Rcpp::_["right_resumes"]=static_cast<double>(counts.right_resumes),
                Rcpp::_["point_resumes"]=static_cast<double>(counts.point_resumes),
                Rcpp::_["replay_moves"]=static_cast<double>(counts.replay_moves),
                Rcpp::_["prefix_visits"]=static_cast<double>(counts.prefix_visits),
                Rcpp::_["evaluated"]=static_cast<double>(counts.evaluated),
                Rcpp::_["arc_reads"]=static_cast<double>(counts.arc_reads),
                Rcpp::_["moves"]=static_cast<double>(counts.moves),
                Rcpp::_["stable_skips"]=static_cast<double>(counts.stable_skips),
                Rcpp::_["skip_runs"]=static_cast<double>(counts.skip_runs),
                Rcpp::_["notices"]=static_cast<double>(counts.notices),
                Rcpp::_["graph_hits"]=static_cast<double>(counts.graph_hits),
                Rcpp::_["coarse_stops"]=static_cast<double>(counts.coarse_stops),
                Rcpp::_["overflow"]=static_cast<double>(counts.overflow),
                Rcpp::_["contractions"]=static_cast<double>(counts.contractions));
            search["reuse"]=stats;
        }
        Rcpp::CharacterVector lower(plan.gaps.size()),upper(plan.gaps.size());
        for (std::size_t i=0;i<plan.gaps.size();++i) {
            lower[i]=plan.gaps[i].lower.str();
            upper[i]=plan.gaps[i].upper ? plan.gaps[i].upper->str() : "Inf";
        }
        search["certified_exclusions"] = Rcpp::DataFrame::create(
            Rcpp::_["lower"]=lower,Rcpp::_["upper"]=upper);
        answer["search_plan"]=search;
    }
    return answer;
}

} // namespace

// [[Rcpp::export(rng = false)]]
Rcpp::List seurat_limited_cpp(int n, Rcpp::IntegerVector i, Rcpp::IntegerVector j,
                           Rcpp::IntegerVector type, Rcpp::NumericVector values,
                           Rcpp::NumericVector overlap, int k,
                           Rcpp::CharacterVector split_points, std::string r_max, int workers,
                           int algorithm, int modularity_fxn, int n_start, int n_iter,
                           int random_seed, int cap, bool merge, bool accelerate=true, bool automatic=false) {
    if (cap < 0) Rcpp::stop("Invalid Seurat cluster cap.");
    if (algorithm != 1 && algorithm != 2) Rcpp::stop("Seurat Louvain algorithm must be 1 or 2.");
    if (modularity_fxn != 1 && modularity_fxn != 2) Rcpp::stop("modularity.fxn must be 1 or 2.");
    if (workers < 1 || n_start < 1 || n_iter < 1) Rcpp::stop("workers, n.start and n.iter must be positive.");
    if (n < 1 || i.size() != j.size() || type.size() != i.size() || k < 0 ||
        (k && overlap.size() != values.size())) Rcpp::stop("Malformed Seurat graph encoding.");

    const auto encoding = encode_weights(values, overlap, k);
    std::vector<mml_s55::Edge> edges;
    Integer total=0;
    edges.reserve(i.size());
    for (R_xlen_t e = 0; e < i.size(); ++e) {
        if ((e & 16383) == 0) poll_path_interrupt();
        if (i[e] < 1 || j[e] > n || i[e] >= j[e] || type[e] < 1 || type[e] > values.size()) {
            Rcpp::stop("Invalid Seurat optimizer edge or weight index.");
        }
        edges.push_back({i[e] - 1, j[e] - 1, encoding.weights[type[e] - 1]});
        total += 2 * edges.back().w;
    }
    // FindClusters reads the lower triangle in compressed-column order.
    // Our R adapter supplies the upper triangle; recover the native visit
    // order of edges independently of input storage.
    std::sort(edges.begin(), edges.end(), [](const auto& a, const auto& b) {
        return std::tie(a.u, a.v) < std::tie(b.u, b.v);
    });
    auto limit = upper_limit(r_max);
    if (modularity_fxn == 2 && (!limit || *limit > 1)) limit = Rational(1);
    CapPlan plan{cap,merge,accelerate,accelerate && automatic,mml_s55::excluded_intervals(n,edges,encoding.scale,modularity_fxn,cap,merge,limit)};
    auto run = [&](const auto& optimizer) {
        std::vector<mml_s55::Edge>().swap(edges);
        return scan_intervals(optimizer,n,split_points,limit,workers,"seurat_exact_trace",plan);
    };
    if (total < (Integer(1)<<63))
        return run(mml_s55::CompactOptimizer(n,edges,encoding.scale,algorithm,modularity_fxn,n_start,n_iter,random_seed));
    return run(mml_s55::Optimizer(n,edges,encoding.scale,algorithm,modularity_fxn,n_start,n_iter,random_seed));
}

// [[Rcpp::export(rng = false)]]
Rcpp::List seurat_path_cpp(int n, Rcpp::IntegerVector i, Rcpp::IntegerVector j,
                           Rcpp::IntegerVector type, Rcpp::NumericVector values,
                           Rcpp::NumericVector overlap, int k,
                           Rcpp::CharacterVector split_points, std::string r_max, int workers,
                           int algorithm, int modularity_fxn, int n_start, int n_iter,
                           int random_seed) {
    return seurat_limited_cpp(n,i,j,type,values,overlap,k,split_points,r_max,workers,
                              algorithm,modularity_fxn,n_start,n_iter,random_seed,0,true);
}

// [[Rcpp::export(rng = false)]]
Rcpp::List leiden_path_cpp(int n, Rcpp::IntegerVector i, Rcpp::IntegerVector j,
                           Rcpp::LogicalVector has_diagonal, Rcpp::CharacterVector split_points,
                           std::string r_max, int workers, int n_iter, int random_seed,
                           Rcpp::IntegerVector initial_membership, Rcpp::IntegerVector node_sizes) {
    if (n < 1 || i.size() != j.size() || has_diagonal.size() != n ||
        initial_membership.size() != n || node_sizes.size() != n)
        Rcpp::stop("Invalid Leiden support graph or control vector dimensions.");
    if (workers < 1 || n_iter < 1 || random_seed < 1)
        Rcpp::stop("Leiden workers, n.iter and effective random seed must be positive.");
    mml_leiden::Level graph(n);
    for (int v = 0; v < n; ++v) {
        if (has_diagonal[v] == NA_LOGICAL || node_sizes[v] < 1 ||
            initial_membership[v] < 0 || initial_membership[v] >= n)
            Rcpp::stop("Invalid Leiden self-loop, node size, or optimizer membership.");
        graph.sizes[v] = node_sizes[v];
        if (has_diagonal[v]) graph.adj[v].emplace_back(v, 1);
    }
    for (R_xlen_t e = 0; e < i.size(); ++e) {
        if ((e & 16383) == 0) poll_path_interrupt();
        if (i[e] < 1 || j[e] > n || i[e] >= j[e]) Rcpp::stop("Invalid Leiden support edge.");
        const int a = i[e] - 1, b = j[e] - 1;
        graph.adj[a].emplace_back(b, 1);
        graph.adj[b].emplace_back(a, 1);
    }
    for (int v = 0; v < n; ++v) {
        auto& row = graph.adj[v];
        std::sort(row.begin(), row.end());
        if (std::adjacent_find(row.begin(), row.end()) != row.end())
            Rcpp::stop("Repeated edges in Leiden support.");
        graph.degree[v] = static_cast<mml_leiden::Weight>(row.size());
    }
    mml_leiden::Optimizer optimizer(std::move(graph), Labels(initial_membership.begin(), initial_membership.end()),
                                    n_iter, random_seed);
    return scan_intervals(optimizer, n, split_points, upper_limit(r_max), workers, "leidenbase_exact_trace");
}

// [[Rcpp::export(rng = false)]]
Rcpp::List guarded_seurat_cpp(Rcpp::List g,Rcpp::List ctl,Rcpp::CharacterVector splits,
                              std::string lower,std::string upper,bool closed,int workers,
                              int cap,bool automatic,double budget,double ceiling) {
    mml_budget::Meter meter(budget,ceiling);mml_budget::Scope guard(&meter);
    Window span(lower,closed);
    int alg=Rcpp::as<int>(ctl["algorithm"]);
    int seed=Rcpp::as<int>(ctl["random.seed"]);
    if(alg==4) return leiden_path_cpp(g["n"],g["i"],g["j"],g["diag"],splits,upper,workers,
                              ctl["n.iter"],std::max(1,seed),g["initial"],g["sizes"]);
    return seurat_limited_cpp(g["n"],g["i"],g["j"],g["type"],g["values"],g["overlap"],g["k"],
                  splits,upper,workers,alg,ctl["modularity.fxn"],ctl["n.start"],ctl["n.iter"],
                  seed,cap,ctl["group.singletons"],ctl["accelerate"],automatic);
}


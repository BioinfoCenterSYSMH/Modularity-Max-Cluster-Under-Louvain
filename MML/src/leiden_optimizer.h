#ifndef MML_LEIDEN_OPTIMIZER_H
#define MML_LEIDEN_OPTIMIZER_H

#include "seurat_trace.h"
#include "interval_threads.h"
#include <algorithm>
#include <cstdint>
#include <deque>
#include <map>
#include <numeric>
#include <random>
#include <vector>

// Exact RBConfiguration Leiden for the symmetric directed support graph used
// by Seurat 5.5 + leidenbase 0.1.36. Control-flow reference: Vincent Traag's
// leidenalg 0.8.10 (Optimiser, GraphHelper and MutableVertexPartition), GPL-3.
namespace mml_leiden {
using mml_s55::Integer;
using mml_s55::Trace;
using Labels = std::vector<int>;
using Weight = std::int64_t; // Unit arcs and sums of sizes on an R int-sized graph.
using Arc = std::pair<int, Weight>;

inline Labels identity(int n) {
    Labels labels(n);
    std::iota(labels.begin(), labels.end(), 0);
    return labels;
}

inline Labels permute(int n, std::mt19937& rng) {
    Labels order = identity(n);
    for (int i = n - 1; i > 0; --i) {
        // The bundled igraph 0.9.8 scales a single MT output in double and
        // truncates. Preserve that draw rule, independent of stdlib shuffles.
        const double uniform = static_cast<double>(rng()) / 4294967296.0;
        int j = static_cast<int>(uniform * (static_cast<double>(i) + 1));
        std::swap(order[i], order[j]);
    }
    return order;
}

struct Level {
    // Outgoing weights. The reverse arc has the same weight, even after
    // contraction. A loop contributes once to each of in- and out-strength.
    std::vector<std::vector<Arc>> adj;
    std::vector<Weight> degree, sizes;
    explicit Level(int n) : adj(n), degree(n), sizes(n) {}
    int count() const { return static_cast<int>(adj.size()); }
};

inline Level contract(const Level& g, const Labels& sub, int groups) {
    Level h(groups);
    std::vector<std::map<int, Weight>> rows(groups);
    for (int v = 0; v < g.count(); ++v) {
        if ((v & 255) == 0) poll_path_interrupt();
        const int c = sub[v];
        h.sizes[c] += g.sizes[v];
        h.degree[c] += g.degree[v];
        for (const auto& edge : g.adj[v]) rows[c][sub[edge.first]] += edge.second;
    }
    for (int c = 0; c < groups; ++c)
        h.adj[c].assign(rows[c].begin(), rows[c].end());
    return h;
}

// The native order sorts by descending total node size, descending number
// of current graph vertices, then ascending old group ID.
inline int renumber(Labels& parts, const Level& g) {
    const int slots = 1 + *std::max_element(parts.begin(), parts.end());
    std::vector<Weight> sizes(slots);
    Labels population(slots);
    for (int v = 0; v < g.count(); ++v) {
        sizes[parts[v]] += g.sizes[v];
        ++population[parts[v]];
    }
    Labels order;
    for (int c = 0; c < slots; ++c) if (population[c]) order.push_back(c);
    std::sort(order.begin(), order.end(), [&](int a, int b) {
        if (sizes[a] != sizes[b]) return sizes[a] > sizes[b];
        if (population[a] != population[b]) return population[a] > population[b];
        return a < b;
    });
    Labels remap(slots);
    for (std::size_t j = 0; j < order.size(); ++j) remap[order[j]] = static_cast<int>(j);
    for (int& c : parts) c = remap[c];
    return static_cast<int>(order.size());
}

struct Gain { Integer intercept, slope; };

// Scope: one graph and one partition on a single level. Temporary group
// sums are sparse per visit and are reset before the next vertex is read.
class Phase {
    const Level& graph;
    Labels& part;
    Weight total;
    std::vector<Weight> mass, links;
    Labels population, empty, choices;
    std::vector<bool> seen;
    int slots;

    Gain gain(int v, int from, int to) const {
        if (to == from || total == 0) return {0, 0};
        // RB quality is unnormalised: within - r * sum(out*in)/total.
        // links excludes loops, whose within contribution never changes.
        return {Integer(2) * total * (links[to] - links[from]),
                Integer(2) * graph.degree[v] * (mass[from] - graph.degree[v] - mass[to])};
    }
public:
    Phase(const Level& g, Labels& p, Weight t)
        : graph(g), part(p), total(t), mass(g.count()), links(g.count()),
          population(g.count()), seen(g.count()), slots(1 + *std::max_element(p.begin(), p.end())) {
        for (int v = 0; v < g.count(); ++v) {
            ++population[p[v]];
            mass[p[v]] += g.degree[v];
        }
        for (int c = 0; c < slots; ++c) if (!population[c]) empty.push_back(c);
    }

    bool visit(int v, const Labels* coarse, Trace& trace) {
        const int from = part[v];
        if (coarse && population[from] != 1) return false;
        for (const auto& [u, weight] : graph.adj[v]) {
            const int c = part[u];
            if (coarse && (*coarse)[u] != (*coarse)[v]) continue;
            if (!seen[c]) { seen[c] = true; choices.push_back(c); }
            if (u != v) links[c] += weight;
        }
        if (!coarse && population[from] > 1) {
            if (empty.empty()) empty.push_back(slots++);
            choices.push_back(empty.back());
        }
        int best = from;
        Gain incumbent{0, 0};
        for (int c : choices) {
            const Gain candidate = gain(v, from, c);
            int comparison;
            if (!coarse && best == from) {
                // Strict comparison with the upstream constant 10*DBL_EPSILON
                // in the original, unnormalised RB quality units.
                comparison = trace.compare((candidate.intercept << 52) - Integer(10) * total,
                                           candidate.slope << 52);
            } else {
                comparison = trace.compare(candidate.intercept - incumbent.intercept,
                                           candidate.slope - incumbent.slope);
            }
            if (comparison > 0 || (coarse && comparison == 0)) {
                best = c; incumbent = candidate;
            }
        }
        for (int c : choices) { seen[c] = false; links[c] = 0; }
        choices.clear();
        if (best == from) return false;
        // Only the top empty ID can be selected. A move to an empty group
        // requires at least two members in the source group.
        if (population[best] == 0) empty.pop_back();
        if (--population[from] == 0) empty.push_back(from);
        ++population[best];
        mass[from] -= graph.degree[v];
        mass[best] += graph.degree[v];
        part[v] = best;
        return true;
    }
};

class Optimizer {
    Level graph;
    Labels initial;
    Weight arc_count;
    int iterations, seed;

    void move(const Level& g, Labels& p, std::mt19937& rng, Trace& trace) const {
        Phase phase(g, p, arc_count);
        const Labels order = permute(g.count(), rng);
        std::deque<int> queue(order.begin(), order.end());
        std::vector<bool> stable(g.count());
        while (!queue.empty()) {
            poll_path_interrupt();
            const int v = queue.front(); queue.pop_front();
            stable[v] = true;
            if (!phase.visit(v, nullptr, trace)) continue;
            for (const auto& edge : g.adj[v]) {
                const int u = edge.first;
                if (stable[u] && p[u] != p[v]) {
                    stable[u] = false;
                    queue.push_back(u);
                }
            }
        }
    }

    Labels refine(const Level& g, const Labels& coarse, std::mt19937& rng, Trace& trace) const {
        Labels sub = identity(g.count());
        Phase phase(g, sub, arc_count);
        for (int v : permute(g.count(), rng)) {
            poll_path_interrupt();
            phase.visit(v, &coarse, trace);
        }
        return sub;
    }

    void optimise(Labels& output, std::mt19937& rng, Trace& trace) const {
        const Level* g = &graph;
        Level contracted(0);
        Labels represented = identity(graph.count());
        Labels current = output;
        for (;;) {
            move(*g, current, rng, trace);
            const int groups = renumber(current, *g);
            for (int v = 0; v < graph.count(); ++v) output[v] = current[represented[v]];
            // Refinement shuffles even on the final level; its RNG state
            // is observable when the next outer iteration starts.
            Labels sub = refine(*g, current, rng, trace);
            const int refined = renumber(sub, *g);
            if (refined == g->count() || groups == g->count()) break;
            Labels next(refined);
            for (int v = 0; v < g->count(); ++v) next[sub[v]] = current[v];
            for (int& v : represented) v = sub[v];
            contracted = contract(*g, sub, refined);
            g = &contracted;
            current = std::move(next);
        }
        renumber(output, graph);
    }
public:
    Optimizer(Level input, Labels p, int iters, int rng_seed)
        : graph(std::move(input)), initial(std::move(p)),
          arc_count(std::accumulate(graph.degree.begin(), graph.degree.end(), Weight(0))),
          iterations(iters), seed(rng_seed) {}

    Labels run(Trace& trace) const {
        std::mt19937 rng(seed);
        Labels output = initial;
        for (int it = 0; it < iterations; ++it) optimise(output, rng, trace);
        return output;
    }
};
} // namespace mml_leiden
#endif

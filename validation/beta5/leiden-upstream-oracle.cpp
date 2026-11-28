// Independent, tiny-graph fixed-r oracle. Calls the original leidenbase
// Optimiser; replaces only its virtual partition score comparison.
#include <Rcpp.h>
#include <boost/multiprecision/cpp_int.hpp>
#include "Optimiser.h"
#include "RBConfigurationVertexPartition.h"
#include <algorithm>
#include <cfloat>
#include <numeric>

using boost::multiprecision::cpp_int;
using Labels = std::vector<size_t>;

class ExactPartition final : public RBConfigurationVertexPartition {
    cpp_int p, q;

    // Recompute the entire directed RB objective. Its common denominator
    // at p/q is q*M, and remains identical across original/coarse graphs.
    cpp_int objective(const Labels& labels) {
        const size_t slots = graph->vcount() + 1;
        std::vector<long> out(slots), in(slots);
        long internal = 0;
        for (size_t e = 0; e < graph->ecount(); ++e) {
            size_t a, b;
            graph->edge(e, a, b);
            long weight = static_cast<long>(graph->edge_weight(e));
            out.at(labels[a]) += weight;
            in.at(labels[b]) += weight;
            if (labels[a] == labels[b]) internal += weight;
        }
        long penalty = std::inner_product(out.begin(), out.end(), in.begin(), 0L);
        long mass = static_cast<long>(graph->total_weight());
        return q * mass * internal - p * penalty;
    }

public:
    ExactPartition(Graph* g, const Labels& labels, const cpp_int& num, const cpp_int& den)
        : RBConfigurationVertexPartition(g, labels, 1.0), p(num), q(den) {}
    ExactPartition* create(Graph* g) override {
        Labels initial(g->vcount());
        std::iota(initial.begin(), initial.end(), 0);
        return new ExactPartition(g, initial, p, q);
    }
    ExactPartition* create(Graph* g, const Labels& labels) override {
        return new ExactPartition(g, labels, p, q);
    }
    double diff_move(size_t vertex, size_t target) override {
        if (graph->total_weight() == 0) return 0;
        Labels labels = membership();
        const cpp_int baseline = objective(labels);
        std::vector<cpp_int> diff;
        for (size_t c = 0; c <= graph->vcount(); ++c) {
            labels[vertex] = c;
            diff.push_back(objective(labels) - baseline);
        }
        // Preserve every comparison, including Optimiser's two literal
        // baselines, zero and 10*DBL_EPSILON = 5/2^51. Only comparisons
        // of scores from the same vertex/state affect upstream decisions.
        cpp_int value = diff.at(target);
        if (value == 0) return 0;
        std::sort(diff.begin(), diff.end());
        size_t rank = std::lower_bound(diff.begin(), diff.end(), value) - diff.begin();
        if (value < 0) return static_cast<double>(rank) - (diff.size()+1);
        cpp_int lhs = value << 51;
        cpp_int rhs = 5 * q * static_cast<long>(graph->total_weight());
        if (lhs > rhs) return static_cast<double>(rank + 1);
        if (lhs == rhs) return 10*DBL_EPSILON;
        return 10*DBL_EPSILON * static_cast<double>(rank+1) / (diff.size()+1);
    }
};

// [[Rcpp::export]]
Rcpp::IntegerMatrix upstream_exact(int vertices, Rcpp::IntegerMatrix arcs,
                                  Rcpp::CharacterVector nums, Rcpp::CharacterVector dens,
                                  int seed, int passes, Rcpp::IntegerVector labels,
                                  Rcpp::IntegerVector sizes) {
    using namespace Rcpp;
    if (vertices < 1 || vertices > 16 || nums.size() != dens.size() ||
        labels.size() != vertices || sizes.size() != vertices || arcs.ncol() != 2)
        stop("Invalid tiny-graph oracle input");
    igraph_vector_t el;
    igraph_vector_init(&el, 2 * arcs.nrow());
    for (int i=0; i<arcs.nrow(); ++i) {
        VECTOR(el)[2*i] = arcs(i,0)-1;
        VECTOR(el)[2*i+1] = arcs(i,1)-1;
    }
    igraph_t input;
    int status = igraph_create(&input, &el, vertices, true);
    igraph_vector_destroy(&el);
    if (status) stop("Original igraph_create failed");
    IntegerMatrix result(vertices, nums.size());
    {
        Labels initial(labels.begin(), labels.end()), node_sizes(sizes.begin(), sizes.end());
        for (auto& x : initial) --x;
        Graph g(&input, node_sizes, 0);
        for (int i=0; i<nums.size(); ++i) {
            checkUserInterrupt();
            ExactPartition part(&g, initial, cpp_int(as<std::string>(nums[i])),
                                             cpp_int(as<std::string>(dens[i])));
            Optimiser optimizer;
            optimizer.set_rng_seed(seed);
            for (int pass=0; pass<passes; ++pass) optimizer.optimise_partition(&part);
            for (int j=0; j<vertices; ++j) result(j,i) = part.membership(j)+1;
        }
    }
    igraph_destroy(&input);
    return result;
}

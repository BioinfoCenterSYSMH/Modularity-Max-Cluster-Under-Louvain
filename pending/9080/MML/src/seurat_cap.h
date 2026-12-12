#ifndef MML_SEURAT_CAP_H
#define MML_SEURAT_CAP_H

#include <algorithm>
#include <numeric>
#include <vector>
#include "seurat_trace.h"
#include "interval_threads.h"

namespace mml_s55 {
// Every initial nonsingleton survives postprocessing. The identities of
// singleton recipients can affect memberships but never this count.
inline int final_count(int n, int groups, int singles, bool merge) {
    if (!merge) return groups - singles + (singles != 0);
    return groups == singles ? n : groups - singles;
}

struct Exclusion {
    Rational lower;
    std::optional<Rational> upper;
};

// At r, use only edges with strictly positive excess. Between consecutive
// edge thresholds the components are constant. Process equal thresholds
// together; an edge vanishes at the point of equality.
inline std::vector<Exclusion> excluded_intervals(int n, const std::vector<Edge>& edges,
        const Integer& scale, int fxn, int cap, bool merge, const std::optional<Rational>& limit) {
    if (!cap) return {};
    struct Threshold {
        int u, v;
        Integer top, bottom;
    };
    std::vector<Integer> degree(n);
    Integer total = 0;
    for (const auto& e : edges) {
        degree[e.u] += e.w;
        degree[e.v] += e.w;
        total += 2 * e.w;
    }
    std::vector<Threshold> order;
    order.reserve(edges.size());
    for (const auto& e : edges) {
        if (fxn == 1) order.push_back({e.u,e.v,total * e.w,degree[e.u] * degree[e.v]});
        else order.push_back({e.u,e.v,e.w,scale});
    }
    std::size_t comparisons = 0;
    auto greater = [&](const Threshold& a, const Threshold& b) {
        if ((++comparisons & 65535) == 0) poll_path_interrupt();
        return a.top * b.bottom > b.top * a.bottom;
    };
    std::sort(order.begin(),order.end(),greater);
    std::vector<int> parent(n), size(n,1);
    std::iota(parent.begin(),parent.end(),0);
    auto root = [&](int x) {
        while (x != parent[x]) {
            parent[x] = parent[parent[x]];
            x = parent[x];
        }
        return x;
    };
    std::vector<Exclusion> excluded;
    int isolated=n, nontrivial=0;
    std::optional<Rational> upper;
    auto record = [&](const Rational& lower) {
        if (limit && lower > *limit) return;
        excluded.push_back({lower,upper});
    };
    auto bound = [&] { return final_count(n,nontrivial+isolated,isolated,merge); };
    // A component with a positive edge must contribute at least one
    // nonsingleton, regardless of permutation, refinement or winning start.
    for (std::size_t i=0; i<order.size();) {
        if ((i & 1023) == 0) poll_path_interrupt();
        const auto& t = order[i];
        const bool above = bound() > cap;
        do {
            const auto& e = order[i++];
            int a=root(e.u), b=root(e.v);
            if (a == b) continue;
            if (size[a] < size[b]) std::swap(a,b);
            isolated -= (size[a]==1) + (size[b]==1);
            nontrivial += 1 - (size[a]>1) - (size[b]>1);
            parent[b]=a;
            size[a]+=size[b];
        } while (i<order.size() && !greater(t,order[i]));
        const bool below = bound() > cap;
        if (above != below) {
            Rational threshold(t.top,t.bottom);
            if (above) record(threshold);
            else upper = threshold;
        }
    }
    if (bound() > cap) record(Rational(0));
    std::reverse(excluded.begin(),excluded.end());
    return excluded;
}
} // namespace mml_s55
#endif

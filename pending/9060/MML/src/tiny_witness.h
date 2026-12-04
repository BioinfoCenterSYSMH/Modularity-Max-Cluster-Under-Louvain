#ifndef MML_TINY_WITNESS_H
#define MML_TINY_WITNESS_H

// The caller supplies sorted original unit order, all internal edge weights
// (including edges with nonpositive score), and complete global-unit degrees.
// Integer is the existing exact arbitrary-precision type. No labels change on
// an inconclusive attempt. Labels on success refer to the first old group.
template<class W> struct TinyBlock {
    static constexpr int max_size = 5;
    int size = 0;
    std::array<W,max_size> degree{};
    std::array<std::array<W,max_size>,max_size> edges{};
};
struct TinyEndpoint {
    const Integer& num;       // exact r / global degree
    const Integer& den;
    int side;                 // +1 right limit, -1 left limit, 0 actual point
};
template<class W>
struct TinyWinner {
    int slot = -1;
    Integer score;
    W volume = 0;
    void offer(int candidate, int source, const W& target_volume, Integer value,
               int side, bool positive_degree) {
        int order = slot < 0 ? 1 : value.compare(score);
        if (!order && side && positive_degree && target_volume != volume)
            order = target_volume < volume ? side : -side;
        if (order > 0 || (!order && (candidate == source || (slot != source && candidate < slot)))) {
            slot = candidate;
            volume = target_volume;
            score = std::move(value);
        }
    }
    bool separated(int source, int side, bool positive_degree) const {
        int sign = score.sign();
        if (!sign && positive_degree && volume != 0) sign = -side;
        return sign > 0 || (sign == 0 && slot == source);
    }
};
template<class W>
bool tiny_witness(const TinyBlock<W>& block, const TinyEndpoint& lo, const TinyEndpoint& hi,
                  std::array<int,5>& labels) {
    const int n = block.size;
    if (n < 2 || n > 5) return false;
    std::array<W,32> degree{};
    std::array<std::array<W,32>,5> links{};
    std::array<int,32> bit_node{};
    std::array<int,5> units{};
    for (int u=0; u<n; ++u) {
        units[u] = 1 << u;
        bit_node[1 << u] = u;
    }
    for (int mask=1; mask < (1 << n); ++mask) {
        const int prev = mask & (mask-1);
        const int v = bit_node[mask ^ prev];
        degree[mask] = degree[prev] + block.degree[v];
        for (int u=0; u<n; ++u) links[u][mask] = links[u][prev] + block.edges[u][v];
    }
    int count = n;
    unsigned visits = 0;
    for (;;) {
        std::array<int,5> group{}, contents = units;
        for (int i=0; i<count; ++i) group[i]=i;
        bool changed;
        do {
            changed = false;
            for (int i=0; i<count; ++i) {
                if (++visits > 512) return false;
                const int unit = units[i], source = group[i];
                contents[source] ^= unit;
                TinyWinner<W> lower, upper;
                const bool positive_degree = degree[unit] != 0;
                for (int c=0; c<count; ++c) {
                    const int target = contents[c];
                    W weight = 0;
                    for (int rest=unit; rest; rest &= rest-1)
                        weight += links[bit_node[rest & -rest]][target];
                    if (c != source && weight == 0) continue;
                    const Integer penalty = Integer(degree[unit]) * degree[target];
                    lower.offer(c,source,degree[target],Integer(weight)*lo.den-penalty*lo.num,lo.side,positive_degree);
                    upper.offer(c,source,degree[target],Integer(weight)*hi.den-penalty*hi.num,hi.side,positive_degree);
                }
                if (lower.slot != upper.slot || !lower.separated(source,lo.side,positive_degree) ||
                    !upper.separated(source,hi.side,positive_degree)) return false;
                contents[lower.slot] |= unit;
                group[i] = lower.slot;
                changed |= lower.slot != source;
            }
        } while (changed);
        // Native contraction assigns new slots in first-encounter order.
        std::array<bool,5> seen{};
        int next_count = 0;
        for (int i=0; i<count; ++i) {
            const int c = group[i];
            if (!seen[c]) { seen[c] = true; units[next_count++] = contents[c]; }
        }
        if (next_count == count) break;
        count = next_count;
    }
    for (int i=0; i<count; ++i) {
        const int part = units[i];
        const int rep = bit_node[part & -part];
        for (int rest=part; rest; rest &= rest-1) labels[bit_node[rest & -rest]] = rep;
    }
    return true;
}
#endif

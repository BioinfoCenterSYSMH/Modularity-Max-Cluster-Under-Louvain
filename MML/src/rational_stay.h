#ifndef SUNLOUVAIN_RATIONAL_STAY_H
#define SUNLOUVAIN_RATIONAL_STAY_H

// P_u(r) sums the positive parts of w_uv - r d_u d_v / B. For disjoint
// communities S,C, their two scores together are at most P_u(r).
// Bin 0 is r=0; bin b>=1 represents 2^(b-1). P is nonincreasing.
class PositiveBudget {
    using Wide = boost::multiprecision::uint128_t;
    static constexpr unsigned max_bins = 65;
    unsigned bins = 0;
    std::vector<std::uint64_t> upper;
    std::uint64_t total = 0;

public:
    PositiveBudget() = default;
    bool enabled() const { return !upper.empty(); }
    PositiveBudget(const BranchLevel<std::uint64_t>& level, std::uint64_t total_degree,
                   const std::vector<std::uint64_t>& thresholds) : total(total_degree) {
        if (thresholds.empty()) return;
        const auto maximum = *std::max_element(thresholds.begin(), thresholds.end());
        // No row has a positive edge residual at an integer >= maximum.
        // UINT64_MAX is the conservative sentinel used by the singleton rule.
        bins = maximum == std::numeric_limits<std::uint64_t>::max() ? max_bins :
               maximum <= 1 ? 1 : 2 + boost::multiprecision::msb(maximum - 1);
        constexpr std::size_t memory_cap = 64u * 1024u * 1024u;
        if (level.degree.size() > (memory_cap / sizeof(std::uint64_t)) / bins) return;
        upper.resize(level.degree.size() * bins);
        for (std::size_t u = 0; u < level.degree.size(); ++u) {
            if ((u & 255) == 0) poll_path_interrupt();
            std::uint64_t add_w[max_bins]{}, add_d[max_bins]{};
            for (const auto& [v, w] : level.adjacency[u]) {
                // Last positive integer r. Equalities contribute zero.
                const Wide observed = Wide(total) * w;
                const Wide penalty = Wide(level.degree[u]) * level.degree[v];
                const auto last = ((observed - 1) / penalty).convert_to<std::uint64_t>();
                const unsigned bin = last ? 1 + boost::multiprecision::msb(last) : 0;
                add_w[bin] += w;
                add_d[bin] += level.degree[v];
            }
            std::uint64_t w_sum = 0, d_sum = 0;
            for (unsigned b = bins; b-- > 0;) {
                w_sum += add_w[b];
                d_sum += add_d[b];
                Wide residual = Wide(total) * w_sum;
                if (b && d_sum) {
                    // All included edges have positive residual at this bin;
                    // the shifted product therefore fits within total*w_sum.
                    residual -= (Wide(level.degree[u]) * d_sum) << (b - 1);
                }
                upper[u * bins + b] = ((residual + total - 1) / total).convert_to<std::uint64_t>();
            }
        }
    }

    bool stays(int u, std::uint64_t degree, std::uint64_t source_edges,
               std::uint64_t remaining_degree, const BranchRange& range) const {
        if (!source_edges || !range.hi || degree > range.hi->max_penalty_degree) return false;
        // A loopless undirected root has d_u <= B/2 and source_edges <= d_u.
        const std::uint64_t twice_edges = 2 * source_edges;
        const unsigned b = range.lo->positive_bin;
        const std::uint64_t budget = b < bins ? upper[static_cast<std::size_t>(u) * bins + b] : 0;
        if (twice_edges < budget) return false;
        const auto twice_slope = range.hi->twice_upper * degree;
        return Wide(twice_edges - budget) * total >= Wide(twice_slope) * remaining_degree;
    }
};

#endif

#ifndef SUNLOUVAIN_RATIONAL_STAY_H
#define SUNLOUVAIN_RATIONAL_STAY_H

// P_u(r) sums the positive parts of w_uv - r d_u d_v / B. For disjoint
// communities S,C, their two scores together are at most P_u(r).
// Bin 0 is r=0; bin b>=1 represents 2^(b-1). P is nonincreasing.
template<class W> class PositiveBudget {
    using Wide = BranchProduct<W>;
    static constexpr unsigned max_bins = 65;
    unsigned bins = 0;
    std::vector<W> upper;
    W total = 0;

public:
    PositiveBudget() = default;
    bool enabled() const { return !upper.empty(); }
    PositiveBudget(const BranchLevel<W>& level, W total_degree,
                   const std::vector<std::uint64_t>& thresholds) : total(total_degree) {
        if (thresholds.empty()) return;
        const auto maximum = *std::max_element(thresholds.begin(), thresholds.end());
        // No row has a positive edge residual at an integer >= maximum.
        // UINT64_MAX is the conservative sentinel used by the singleton rule.
        bins = maximum == std::numeric_limits<std::uint64_t>::max() ? max_bins :
               maximum <= 1 ? 1 : 2 + boost::multiprecision::msb(maximum - 1);
        constexpr std::size_t memory_cap = 64u * 1024u * 1024u;
        if (level.degree.size() > (memory_cap / sizeof(W)) / bins) return;
        upper.resize(level.degree.size() * bins);
        for (std::size_t u = 0; u < level.degree.size(); ++u) {
            if ((u & 255) == 0) poll_path_interrupt();
            W add_w[max_bins]{}, add_d[max_bins]{};
            std::uint64_t row_bins = 0;
            if (mml_eng::current && (u % 128 == 0)) {
                mml_eng::position(u + 1, level.degree.size());
                mml_eng::tick();
            }
            level.raw_edges(static_cast<int>(u), 0, [&](int v, const W& w) {
                // Last positive integer r. Equalities contribute zero.
                unsigned bin = 0;
                if constexpr (std::is_same_v<W, Branch128>) {
#if defined(__SIZEOF_INT128__)
                    const auto words = [](const Branch128& x) -> bin64::Pair {
                        return {static_cast<std::uint64_t>(x), static_cast<std::uint64_t>(x >> 64)};
                    };
                    bin = bin64::positive_bin(words(total), words(w), words(level.degree[u]), words(level.degree[v]));
#else
                const Wide observed = Wide(total) * w;
                const Wide penalty = Wide(level.degree[u]) * level.degree[v];
                    // Only floor(log2((observed-1)/penalty)) is needed.
                    // Align leading bits and compare once, with no wide divide.
                    if (observed > penalty) {
                        const Wide x = observed - 1;
                        unsigned bit = boost::multiprecision::msb(x) - boost::multiprecision::msb(penalty);
                        if ((penalty << bit) > x) --bit;
                        bin = 1 + std::min(63u, bit);
                    }
#endif
                } else {
                const Wide observed = Wide(total) * w;
                const Wide penalty = Wide(level.degree[u]) * level.degree[v];
                    const auto last = ((observed - 1) / penalty).template convert_to<std::uint64_t>();
                    bin = last ? 1 + boost::multiprecision::msb(last) : 0;
                }
                ++row_bins;
                add_w[bin] += w;
                add_d[bin] += level.degree[v];
            });
#if defined(__SIZEOF_INT128__)
            if constexpr (std::is_same_v<W, Branch128>) mml_eng::add(mml_eng::bins_limbs, row_bins);
            else
#endif
            mml_eng::add(mml_eng::bins_other, row_bins);
            W w_sum = 0, d_sum = 0;
            for (unsigned b = bins; b-- > 0;) {
                w_sum += add_w[b];
                d_sum += add_d[b];
                Wide residual = Wide(total) * w_sum;
                if (b && d_sum) {
                    // All included edges have positive residual at this bin;
                    // the shifted product therefore fits within total*w_sum.
                    residual -= (Wide(level.degree[u]) * d_sum) << (b - 1);
                }
                upper[u * bins + b] = static_cast<W>((residual + total - 1) / total);
            }
        }
    }

    bool stays(int u, const W& degree, const W& source_edges,
               const W& remaining_degree, const BranchRange& range) const {
        if (!source_edges || !range.hi) return false;
        if constexpr (std::is_same_v<W, std::uint64_t>) {
            if (degree > range.hi->max_penalty_degree) return false;
        } else {
            if (!range.hi->usable_upper || (range.hi->twice_upper &&
                degree > std::numeric_limits<W>::max() / range.hi->twice_upper)) return false;
        }
        // A loopless undirected root has d_u <= B/2 and source_edges <= d_u.
        const W twice_edges = 2 * source_edges;
        const unsigned b = range.lo->positive_bin;
        const W budget = b < bins ? upper[static_cast<std::size_t>(u) * bins + b] : W(0);
        if (twice_edges < budget) return false;
        const W twice_slope = range.hi->twice_upper * degree;
        return Wide(twice_edges - budget) * total >= Wide(twice_slope) * remaining_degree;
    }
};

#endif

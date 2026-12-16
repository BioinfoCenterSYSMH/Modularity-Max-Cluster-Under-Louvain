#ifndef MML_SEURAT_ROW_H
#define MML_SEURAT_ROW_H
#include "seurat_trace.h"
#include <cstdint>
#include <type_traits>

namespace mml_s55 {
// For the compact graph, all edge sums and masses are < 2^63.
// floor(2^126 * cost / link) is a rigorous lower approximation shared
// by all nodes. Its two 63-bit halves give a per-row filter. If the
// resulting intervals touch, the original integer comparison decides.
class RowScale {
    const Integer links;
    const Integer cost;
    static constexpr std::uint64_t base = std::uint64_t(1) << 63;
    std::uint64_t high=base, low=0;
public:
    RowScale(const Trace& trace, const Integer& a, const Integer& b, bool compact)
        : links(a * trace.denominator_at_start()), cost(b * trace.numerator_at_start()) {
        if (compact && cost < links) {
            const Integer q = (cost << 126) / links;
            high = (q >> 63).convert_to<std::uint64_t>();
            low = (q & (base-1)).convert_to<std::uint64_t>();
        }
    }

#if defined(__SIZEOF_INT128__)
    // A sufficient test on a fresh singleton level. factor / 2^63
    // underestimates the exact price per unit mass. Inconclusive rows
    // cause the normal exact local scan, including ties.
    template<class Row>
    bool no_positive_arc(int u, const Row& row,const std::vector<std::uint64_t>& mass) const {
        using Wide=unsigned __int128;
        if (high>=base) return false;
        const Wide factor=Wide(high)*mass[u]+((Wide(low)*mass[u])>>63);
        if (factor>=base) return false;
        for (const auto& a:row) if (a.neighbor>u &&
                (Wide(a.weight)<<63)>factor*mass[a.neighbor]) return false;
        return true;
    }
#endif

    template<class Weight>
    int winner(const std::vector<int>& ids, const std::vector<Weight>& weights,
               const std::vector<Weight>& volumes, const Weight& degree, Trace& trace) const {
        int best = -1, point = -1;
        if (ids.empty()) return best;
#if defined(__SIZEOF_INT128__)
        if constexpr (std::is_same_v<Weight,std::uint64_t>) {
            using Wide = unsigned __int128;
            const Wide factor = Wide(high) * degree + ((Wide(low) * degree) >> 63);
            if (high < base && factor < base) {
                __int128 top=0;
                std::uint64_t top_mass=0, top_links=0;
                for (int c : ids) {
                    const auto v=volumes[c], w=weights[c];
                    const __int128 value = (__int128(w) << 63) - __int128(v * factor);
                    const __int128 gap = value - top;
                    int sign;
                    if (gap > __int128(2)*v) sign=1;
                    else if (gap < -__int128(2)*top_mass) sign=-1;
                    else if (v == top_mass) sign=(w>top_links)-(w<top_links);
                    else {
                        Integer exact = (Integer(w)-top_links)*links - (Integer(v)-top_mass)*degree*cost;
                        sign = exact.sign();
                    }
                    if (sign > 0) point=c;
                    else if (sign == 0) point=std::min(point,c);
                    if (sign > 0 || (sign == 0 && best >= 0 &&
                            (!trace.right ? c < best : v < top_mass || (v == top_mass && c < best)))) {
                        top=value;
                        top_links=w;
                        top_mass=v;
                        best=c;
                    }
                }
                if (trace.right && point != best) trace.differs_at_start=true;
                return best;
            }
        }
#endif
        Integer best_value = 0;
        const Integer unit_cost = degree * cost;
        for (int c : ids) {
            Integer value = weights[c] * links - volumes[c] * unit_cost;
            if (value > best_value) {
                best_value = std::move(value);
                best = point = c;
            } else if (value == best_value) {
                point = std::min(point, c);
                if (!trace.right) best = point;
                else if (best >= 0 && (volumes[c] < volumes[best] ||
                         (volumes[c] == volumes[best] && c < best))) best = c;
            }
        }
        if (trace.right && point != best) trace.differs_at_start=true;
        return best;
    }
};
} // namespace mml_s55
#endif

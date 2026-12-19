#ifndef MML_ROW_THRESHOLD_FAST_H
#define MML_ROW_THRESHOLD_FAST_H

// Compare w/d for two neighbors of the same node. Every w and d is
// nonnegative and bounded by the largest degree. Right-shifting both columns
// by the same amount gives enclosing intervals in common units. Each lower
// endpoint is below 2^30, so both upper products fit in 61 unsigned bits.
enum class RowRatioMethod { bounds, limbs, arbitrary };

struct RowRatioKey {
    std::uint64_t weight = 0, degree = 0;
};

class RowRatioBounds {
    unsigned shift = 0;
    std::vector<std::uint64_t> degrees;
    bool all_pair = false;

    std::uint64_t top(const Integer& x) const {
        if (!shift) return x.convert_to<std::uint64_t>();
        if (all_pair)
            return static_cast<std::uint64_t>(x.convert_to<Branch128>() >> shift);
        return (x >> shift).convert_to<std::uint64_t>();
    }
public:
    explicit RowRatioBounds(const std::vector<Integer>& volumes) {
        degrees.reserve(volumes.size());
        const auto biggest = std::max_element(volumes.begin(), volumes.end());
        if (biggest != volumes.end() && *biggest > 0) {
            const unsigned bits = 1 + boost::multiprecision::msb(*biggest);
            shift = bits > 30 ? bits - 30 : 0;
            all_pair = bits <= 128;
        }
        for (const auto& d : volumes) degrees.push_back(top(d));
    }

    RowRatioKey key(const Integer& weight, int neighbor) const {
        return {top(weight), degrees[neighbor]};
    }

    bool greater(RowRatioKey a, RowRatioKey b, const Integer& w, const Integer& d,
                 const Integer& old_w, const Integer& old_d, RowRatioMethod& how) const {
        how = RowRatioMethod::bounds;
        if (a.weight * b.degree >= (b.weight + 1) * (a.degree + 1)) return true;
        if (b.weight * a.degree >= (a.weight + 1) * (b.degree + 1)) return false;
#if defined(__SIZEOF_INT128__)
        if (all_pair || (boost::multiprecision::msb(w) < 128 &&
                         boost::multiprecision::msb(d) < 128 &&
                         boost::multiprecision::msb(old_w) < 128 &&
                         boost::multiprecision::msb(old_d) < 128)) {
            how = RowRatioMethod::limbs;
            const auto words = [](const Integer& x) {
                auto y = x.convert_to<Branch128>();
                return bin64::Pair{static_cast<std::uint64_t>(y), static_cast<std::uint64_t>(y >> 64)};
            };
            const auto lhs = bin64::multiply(words(w), words(old_d));
            const auto rhs = bin64::multiply(words(old_w), words(d));
            return std::lexicographical_compare(rhs.rbegin(), rhs.rend(), lhs.rbegin(), lhs.rend());
        }
#endif
        how = RowRatioMethod::arbitrary;
        return w * old_d > old_w * d;
    }
};
#endif

#include <Rcpp.h>
#include <boost/multiprecision/cpp_int.hpp>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numeric>

namespace {
using Integer = boost::multiprecision::cpp_int;
using Rational = boost::multiprecision::cpp_rational;

struct Midpoint {
    std::int64_t num, den;
    double rounded;

    Midpoint(int k, std::int64_t left)
        : num((2LL * k) * left + k - left * (left + 1)),
          den((2LL * k - left) * (2LL * k - left - 1)),
          rounded(static_cast<double>(num) / static_cast<double>(den)) {}

    bool above(double weight, double scale, double normalized) const {
        // The rounded quotient and the rounded midpoint are monotone images
        // of their exact values. For k<=65536 both midpoint integers convert
        // exactly to binary64. An equal rounded pair requires an exact test.
        if (normalized != rounded) return normalized > rounded;
        return Rational(weight) * den > Rational(scale) * num;
    }
};

int nearest(double weight, double scale, int k) {
    const double normalized = weight / scale;
    int lo = 1, hi = k;
    while (lo < hi) {
        const int mid = lo + (hi - lo) / 2;
        if (Midpoint(k, mid).above(weight, scale, normalized)) lo = mid + 1;
        else hi = mid;
    }
    return lo;
}

// Every stored double is an integer multiple of the unit chosen from the
// smallest positive weight. Products by the small dictionary denominators
// and comparisons of unnormalized errors can then use integers throughout.
class WeightUnits {
    int base_exponent;
public:
    const Integer maximum;

    WeightUnits(double least_positive, double scale)
        : base_exponent(std::ilogb(least_positive) - 52), maximum(encode(scale)) {}

    Integer encode(double value) const {
        if (value == 0) return 0;
        int exponent;
        const double mantissa = std::frexp(value, &exponent);
        const auto significand = static_cast<std::uint64_t>(std::ldexp(mantissa, 53));
        return Integer(significand) << (exponent - 53 - base_exponent);
    }
};

struct Error {
    Integer num = 0;
    int den = 1;

    void include(const WeightUnits& units, double weight, int k, int code) {
        const int d = 2 * k - code;
        const Integer n = abs(units.encode(weight) * d - units.maximum * code);
        if (n * den > num * d) {
            num = n;
            den = d;
        }
    }

    bool smaller_than(const Error& other) const {
        return num * other.den < other.num * den;
    }
};

Error worst_error(const Rcpp::NumericVector& sorted, const WeightUnits& units,
                  double scale, int k, const Error* incumbent) {
    Error result;
    if (sorted.size() <= 2 * k) {
        for (double value : sorted) {
            result.include(units, value, k, nearest(value, scale, k));
            if (incumbent && !result.smaller_than(*incumbent)) break;
        }
        return result;
    }

    // In a region assigned to one Jaccard value, the largest distance is
    // attained at the first or last observation. Search the exact midpoint
    // in the sorted raw weights; ties belong to the lower dictionary entry.
    auto first = sorted.begin();
    const auto end = sorted.end();
    for (int code = 1; code <= k && first != end; ++code) {
        auto next = end;
        if (code < k) {
            const Midpoint midpoint(k, code);
            next = std::partition_point(first, end, [&](double weight) {
                return !midpoint.above(weight, scale, weight / scale);
            });
        }
        if (first != next) {
            result.include(units, *first, k, code);
            if (next - first > 1) result.include(units, *(next - 1), k, code);
            if (incumbent && !result.smaller_than(*incumbent)) break;
        }
        first = next;
    }
    return result;
}
}

// [[Rcpp::export(rng = false)]]
Rcpp::IntegerVector nearest_jaccard_cpp(Rcpp::NumericVector weights, double scale, int k) {
    if (k < 1 || k > 65536 || !std::isfinite(scale) || scale < 1)
        Rcpp::stop("Invalid Jaccard dictionary or scale.");
    Rcpp::IntegerVector codes(weights.size());
    for (R_xlen_t i = 0; i < weights.size(); ++i) {
        if ((i & 65535) == 0) Rcpp::checkUserInterrupt();
        if (!(weights[i] >= 0 && weights[i] <= scale)) Rcpp::stop("Invalid projection weight.");
        codes[i] = nearest(weights[i], scale, k);
    }
    return codes;
}

// [[Rcpp::export(rng = false)]]
int scaled_exact_k_cpp(Rcpp::NumericVector sorted, double scale, int limit) {
    if (!sorted.size()) return 1;
    if (sorted.size() > limit || sorted[0] <= 0) return NA_INTEGER;
    WeightUnits units(sorted[0], scale);
    std::int64_t joint = 1;
    for (R_xlen_t i = 0; i < sorted.size(); ++i) {
        if ((i & 4095) == 0) Rcpp::checkUserInterrupt();
        // If x=v/S, its inverse Jaccard code is k*(2v)/(S+v).
        // The reduced denominator therefore divides every compatible k.
        const Integer v = units.encode(sorted[i]);
        const Integer den = units.maximum + v;
        const Integer twice = 2 * v;
        const Integer divisor = den / boost::multiprecision::gcd(den, twice);
        if (divisor > limit) return NA_INTEGER;
        joint = std::lcm(joint, divisor.convert_to<std::int64_t>());
        if (joint > limit) return NA_INTEGER;
    }
    return static_cast<int>(joint);
}

// [[Rcpp::export(rng = false)]]
int minimax_jaccard_cpp(Rcpp::NumericVector sorted, double scale, int limit) {
    if (!sorted.size()) return 1;
    if (limit < 1 || limit > 128 || sorted[0] <= 0 || sorted[sorted.size()-1] > scale)
        Rcpp::stop("Invalid positive projection weights or minimax limit.");
    WeightUnits units(sorted[0], scale);
    int best_k = 1;
    Error best = worst_error(sorted, units, scale, 1, nullptr);
    for (int k = 2; k <= limit; ++k) {
        Rcpp::checkUserInterrupt();
        Error next = worst_error(sorted, units, scale, k, &best);
        if (next.smaller_than(best)) {
            best_k = k;
            best = std::move(next);
        }
    }
    return best_k;
}

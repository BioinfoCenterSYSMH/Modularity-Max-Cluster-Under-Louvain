#ifndef MML_SIMPLE_BRANCH_H
#define MML_SIMPLE_BRANCH_H

// A boundary stores rho = resolution / total weighted degree. Neighbour and
// community weights stay integral, including tests at single-point ties.
struct BranchBound {
    Rational rho;
    Integer num, den;
    double approximate;
    std::string text;
    std::uint64_t floor_resolution;
    unsigned positive_bin = 0;
    std::uint64_t twice_upper = 0, max_penalty_degree = 0;

    BranchBound(Rational value, const Integer& total)
        : rho(std::move(value)), num(numerator(rho)), den(denominator(rho)),
          approximate(std::numeric_limits<double>::quiet_NaN()),
          text() {
        const Rational resolution = rho * total;
        text = resolution.str();
        const Integer q = numerator(resolution) / denominator(resolution);
        constexpr auto limit = std::numeric_limits<std::uint64_t>::max() - 1;
        floor_resolution = q >= limit ? limit : q.convert_to<std::uint64_t>();
        if (floor_resolution) positive_bin = 1 + boost::multiprecision::msb(Integer(floor_resolution));
        const Integer ceil_resolution = q + (numerator(resolution) % denominator(resolution) != 0);
        if (ceil_resolution <= limit / 2) {
            twice_upper = 2 * ceil_resolution.convert_to<std::uint64_t>();
            max_penalty_degree = twice_upper ? std::numeric_limits<std::uint64_t>::max() / twice_upper :
                                               std::numeric_limits<std::uint64_t>::max();
        }
        if (num == 0) approximate = 0;
        // The numerator and denominator each convert to a finite normal
        // double; a quotient with a subnormal value disables the filter.
        else if (boost::multiprecision::msb(num) < 1000 && boost::multiprecision::msb(den) < 1000) {
            const double ratio = num.convert_to<double>() / den.convert_to<double>();
            if (std::isnormal(ratio)) approximate = ratio;
        }
    }
};

using BranchEnd = std::shared_ptr<const BranchBound>;

struct BranchRange {
    BranchEnd lo, hi;   // A missing upper end is positive infinity.
    bool lc, rc;
    // Point children and an equal pair of input bounds share the same object.
    bool point() const { return lo == hi; }
};

struct BranchPiece {
    BranchRange range;
    int target;
};

template<class W>
W branch_weight(const Integer& x) {
    if constexpr (std::is_same_v<W, Integer>) return x;
    else return x.template convert_to<W>();
}

template<class W>
double branch_double(const W& x) {
    if constexpr (std::is_same_v<W, Integer>) return x.template convert_to<double>();
    else return static_cast<double>(x);
}

// Packed adjacency is immutable and shared by sibling states.
template<class W>
struct BranchLevel {
    std::vector<std::vector<std::pair<int, W>>> adjacency;
    std::vector<W> degree;
    // Marks communities of exactly one previous-level unit, not necessarily
    // one original cell. The mark certifies the stay decision at contraction.
    std::vector<unsigned char> inherited_singleton;

    explicit BranchLevel(const Network& input) : adjacency(input.volume.size()) {
        degree.reserve(adjacency.size());
        for (std::size_t u = 0; u < adjacency.size(); ++u) {
            degree.push_back(branch_weight<W>(input.volume[u]));
            auto& row = adjacency[u];
            row.reserve(input.adjacency[u].size());
            for (const auto& [v, w] : input.adjacency[u]) row.emplace_back(v, branch_weight<W>(w));
        }
    }

    // Pack a contracted level directly. Clean cached rows already contain
    // weights to whole old communities: map their slots onto the new IDs.
    // For a merged source, add the rows of its members. Preserve full weighted
    // degrees (including internal edges) but omit internal edges from adjacency.
    BranchLevel(const BranchLevel& old, const Labels& group, const Labels& ids,
                int count, const SimpleMoveCacheT<W>& cache)
        : adjacency(count), degree(count), inherited_singleton(count) {
        Labels first(count, -1), next(group.size());
        for (int u = static_cast<int>(group.size()) - 1; u >= 0; --u) {
            const int c = group[u];
            next[u] = first[c];
            first[c] = u;
            degree[c] += old.degree[u];
        }
        std::vector<W> weights(count);
        Labels targets;
        bool any_singleton = false;
        for (int c = 0; c < count; ++c) {
            if ((c & 255) == 0) poll_path_interrupt();
            auto& row = adjacency[c];
            const int u0 = first[c];
            if (next[u0] == -1) {
                inherited_singleton[c] = 1;
                any_singleton = true;
                if (const auto* sums = cache.clean_sums(u0)) {
                    row.reserve(sums->size());
                    for (const auto& [slot, w] : *sums) {
                        const int other = ids[slot];
                        if (other != c) row.emplace_back(other, w);
                    }
                    continue;
                }
            }
            targets.clear();
            auto add = [&](int other, const W& w) {
                if (other == c) return;
                if (weights[other] == 0) targets.push_back(other);
                weights[other] += w;
            };
            for (int u = u0; u >= 0; u = next[u]) {
                if (const auto* sums = cache.clean_sums(u)) {
                    for (const auto& [slot, w] : *sums) add(ids[slot], w);
                } else {
                    for (const auto& [v, w] : old.adjacency[u]) add(group[v], w);
                }
            }
            row.reserve(targets.size());
            for (int other : targets) {
                row.emplace_back(other, weights[other]);
                weights[other] = 0;
            }
        }
        if (!any_singleton) inherited_singleton.clear();
    }
};

template<class W>
struct BranchState {
    std::shared_ptr<const BranchLevel<W>> level;
    Labels labels, group;
    std::vector<W> volume;
    // Only the packed original level uses the multi-cell certificate. Each
    // entry is the current edge sum into this unit's own group, excluding self.
    std::vector<W> inside;
    int unit = 0;
    bool changed = false;
    SimpleMoveCacheT<W> cache;
    bool first_inherited_sweep;

    BranchState(std::shared_ptr<const BranchLevel<W>> g, Labels mapping, bool track_inside = false)
        : level(std::move(g)), labels(std::move(mapping)), group(level->degree.size()), volume(level->degree),
          inside(track_inside ? group.size() : 0), cache(group.size()), first_inherited_sweep(!level->inherited_singleton.empty()) {
        std::iota(group.begin(), group.end(), 0);
    }
    // Sibling branches populate their own scratch cache lazily.
    BranchState(const BranchState& s)
        : level(s.level), labels(s.labels), group(s.group), volume(s.volume), inside(s.inside),
          unit(s.unit), changed(s.changed), cache(group.size()), first_inherited_sweep(s.first_inherited_sweep) {}
    BranchState(BranchState&&) = default;
    BranchState& operator=(BranchState&&) = default;

    void apply(int winner) {
        const int source = group[unit];
        if (winner != source) {
            const W& d = level->degree[unit];
            volume[source] -= d;
            volume[winner] += d;
            group[unit] = winner;
            changed = true;
            if (inside.empty()) {
                cache.moved(*level, unit, source, winner);
            } else {
                W new_inside = 0;
                cache.moved(*level, unit, source, winner, [&](int v, const W& w) {
                    if (group[v] == source) inside[v] -= w;
                    if (group[v] == winner) {
                        inside[v] += w;
                        new_inside += w;
                    }
                });
                inside[unit] = new_inside;
            }
        }
        ++unit;
    }

    // Return true when the current complete sweep terminates this path.
    bool finish_sweep() {
        if (changed) {
            changed = false;
            unit = 0;
            first_inherited_sweep = false;
            return false;
        }
        Labels ids(group.size(), -1);
        int count = 0;
        for (int& id : group) {
            if (ids[id] < 0) ids[id] = count++;
            id = ids[id];
        }
        for (int& label : labels) label = group[label];
        if (static_cast<std::size_t>(count) == group.size()) return true;
        auto next = std::make_shared<BranchLevel<W>>(*level, group, ids, count, cache);
        *this = BranchState(std::move(next), std::move(labels));
        return false;
    }
};

template<class W>
struct BranchScratch {
    std::vector<W> links;
    std::vector<bool> active;
    Labels targets;
    explicit BranchScratch(std::size_t n) : links(n), active(n, false) { targets.reserve(n); }

    void collect(BranchState<W>& s) {
        const int u = s.unit, source = s.group[u];
        s.cache.collect(*s.level, u, s.group, source, targets, links, active);
    }
    void clear() {
        for (int t : targets) {
            links[t] = 0;
            active[t] = false;
        }
    }
};

inline bool branch_prefers(int a, int b, int source) {
    return a == source || (b != source && a < b);
}

// Select at an exact endpoint (side 0), just to its right (+1) or left (-1).
// A floating comparison is used only if disjoint error bounds prove its sign.
// Integer conversions, the normalized resolution and products are rounded
// separately. On normal binary64 values a 32-epsilon bound comfortably covers
// all these roundoffs (ratio, degree, volume, two products, subtraction and
// final comparison). The additive 32*min_normal covers subnormal differences.
// The filter is restricted to machine-word weights. Ambiguity, arbitrary
// precision weights and nonfinite/underflowed scales go to exact integers.
template<class W>
int branch_winner(const BranchState<W>& s, const BranchScratch<W>& work,
                  const BranchEnd& end, int side) {
    const int u = s.unit, source = s.group[u];
    int best = source;
    if (!end) {
        for (int c : work.targets) {
            if (s.volume[c] < s.volume[best] ||
                (s.volume[c] == s.volume[best] && (work.links[c] > work.links[best] ||
                 (work.links[c] == work.links[best] && branch_prefers(c, best, source))))) best = c;
        }
        return best;
    }
    const W& degree = s.level->degree[u];
    double scale = 0;
    bool filter = false;
    if constexpr (!std::is_same_v<W, Integer>) {
        scale = end->approximate * branch_double(degree);
        filter = std::isnormal(scale) || end->num == 0;
    }
    constexpr double epsilon = 32 * std::numeric_limits<double>::epsilon();
    constexpr double absolute = 32 * std::numeric_limits<double>::min();
    double best_value = 0, best_radius = 0;
    std::optional<Integer> scaled_exact;
    auto approximate = [&](int t, double& value, double& radius) {
        const double w = branch_double(work.links[t]);
        const double p = scale * branch_double(s.volume[t]);
        value = w - p;
        radius = epsilon * (w + p) + absolute;
    };
    if (filter) approximate(best, best_value, best_radius);
    for (int t : work.targets) {
        if (t == source) continue;
        double value = 0, radius = 0;
        int order = 0;
        if (filter) {
            approximate(t, value, radius);
            const double delta = value - best_value;
            const double tolerance = radius + best_radius;
            if (delta > tolerance) order = 1;
            else if (delta < -tolerance) order = -1;
        }
        if (order == 0) {
            if (s.volume[t] == s.volume[best] || end->num == 0) {
                order = work.links[t] > work.links[best] ? 1 : (work.links[t] < work.links[best] ? -1 : 0);
            } else {
                if (!scaled_exact) scaled_exact.emplace(Integer(degree) * end->num);
                const Integer diff = (Integer(work.links[t]) - work.links[best]) * end->den -
                                     (Integer(s.volume[t]) - s.volume[best]) * *scaled_exact;
                order = diff.sign();
            }
            if (order == 0 && side && s.volume[t] != s.volume[best])
                order = (s.volume[t] < s.volume[best] ? 1 : -1) * side;
        }
        if (order > 0 || (order == 0 && branch_prefers(t, best, source))) {
            best = t;
            best_value = value;
            best_radius = radius;
        }
    }
    return best;
}

// Only called when the endpoint decisions disagree. Sort by slope and keep
// the previous surviving line on a stack. A line exposed only at a single
// intersection can drop off the stack: at each knot we compare ALL candidates
// with the point tie rule and explicitly emit that point's decision.
template<class W>
std::vector<BranchPiece> branch_envelope(BranchState<W>& s, const BranchScratch<W>& work,
                                         const BranchRange& range, const Integer& total, int left, int right) {
    const int u = s.unit, source = s.group[u];
    std::vector<BranchPiece> pieces;
    auto emit = [&](BranchEnd lo, BranchEnd hi, bool lc, bool rc, int target) {
        if (!pieces.empty() && pieces.back().target == target) {
            pieces.back().range.hi = std::move(hi);
            pieces.back().range.rc = rc;
        } else pieces.push_back({{std::move(lo), std::move(hi), lc, rc}, target});
    };

    // Two endpoint-winning lines give an exact certificate when they meet
    // on top of the envelope. Every challenger then lies below the left
    // winner at both ends of the left interval, and similarly on the
    // right. At infinity the right winner has maximal slope. The existing
    // point tie rule alone determines which target owns the knot.
    if (s.volume[left] > s.volume[right] && work.links[left] > work.links[right]) {
        const Integer rise = Integer(work.links[left]) - work.links[right];
        const Integer run = Integer(s.volume[left]) - s.volume[right];
        const Rational rho(rise, Integer(s.level->degree[u]) * run);
        // Endpoint coincidences, parallel lines and a strictly higher
        // challenger continue through the general envelope algorithm.
        if (range.lo->rho < rho && (!range.hi || rho < range.hi->rho)) {
            auto cut = std::make_shared<BranchBound>(rho, total);
            const int middle = branch_winner(s, work, cut, 0);
            if (middle == left || middle == right ||
                (Integer(work.links[middle]) - work.links[left]) * run ==
                    (Integer(s.volume[middle]) - s.volume[left]) * rise) {
                emit(range.lo, cut, range.lc, false, left);
                emit(cut, cut, true, true, middle);
                emit(cut, range.hi, false, range.rc, right);
                return pieces;
            }
        }
    }
    Labels order = work.targets;
    std::sort(order.begin(), order.end(), [&](int a, int b) {
        if (s.volume[a] != s.volume[b]) return s.volume[a] > s.volume[b];
        if (work.links[a] != work.links[b]) return work.links[a] > work.links[b];
        if (a == b) return false;
        return branch_prefers(a, b, source);
    });
    Labels hull;
    std::vector<Rational> knots; // knots[i] separates hull[i] and hull[i+1].
    for (int t : order) {
        if (!hull.empty() && s.volume[hull.back()] == s.volume[t]) continue;
        while (!hull.empty()) {
            const int p = hull.back();
            auto intersection = [&]() -> Rational {
                return Rational(Integer(work.links[p]) - work.links[t],
                                Integer(s.level->degree[u]) * (Integer(s.volume[p]) - s.volume[t]));
            };
            Rational cut = s.cache.cached_intersection(u, source, p, t, intersection);
            if (knots.empty() || cut > knots.back()) {
                knots.push_back(std::move(cut));
                break;
            }
            hull.pop_back();
            knots.pop_back();
        }
        hull.push_back(t);
    }
    if (range.lc) emit(range.lo, range.lo, true, true, branch_winner(s, work, range.lo, 0));
    auto first = std::upper_bound(knots.begin(), knots.end(), range.lo->rho);
    std::size_t line = static_cast<std::size_t>(std::distance(knots.begin(), first));
    BranchEnd lo = range.lo;
    for (; line < knots.size() && (!range.hi || knots[line] < range.hi->rho); ++line) {
        auto cut = std::make_shared<BranchBound>(knots[line], total);
        emit(lo, cut, false, false, hull[line]);
        emit(cut, cut, true, true, branch_winner(s, work, cut, 0));
        lo = std::move(cut);
    }
    emit(lo, range.hi, false, false, hull[line]);
    if (range.hi && range.rc) emit(range.hi, range.hi, true, true, branch_winner(s, work, range.hi, 0));
    return pieces;
}

#include "simple_packed_score.h"
#include "rational_stay.h"

inline std::vector<std::uint64_t> root_stay_thresholds(const Network& graph, const Integer& total) {
    constexpr auto disabled = std::numeric_limits<std::uint64_t>::max();
    std::vector<std::uint64_t> thresholds(graph.volume.size(), disabled);
    for (std::size_t u = 0; u < graph.volume.size(); ++u) {
        const Integer& degree = graph.volume[u];
        if (degree == 0 || graph.adjacency[u].empty()) {
            thresholds[u] = 0;
            continue;
        }
        Integer max_weight = 0, max_degree = 1;
        for (const auto& [v, weight] : graph.adjacency[u]) {
            if (weight * max_degree > max_weight * graph.volume[v]) {
                max_weight = weight;
                max_degree = graph.volume[v];
            }
        }
        const Integer den = degree * max_degree;
        const Integer ceil_t = (total * max_weight + den - 1) / den;
        if (ceil_t < disabled) thresholds[u] = ceil_t.convert_to<std::uint64_t>();
    }
    return thresholds;
}

template<class W>
struct BranchInput {
    const Network& original;
    const Integer& total;
    std::shared_ptr<const BranchLevel<W>> root;
    std::vector<std::uint64_t> thresholds;
    PositiveBudget positive;
    std::size_t max_pending;

    BranchInput(const Network& graph, const Integer& total_degree)
        : original(graph), total(total_degree), root(std::make_shared<BranchLevel<W>>(graph)),
          thresholds(root_stay_thresholds(graph, total_degree)) {
        if constexpr (std::is_same_v<W, std::uint64_t>)
            positive = PositiveBudget(*root, total.convert_to<std::uint64_t>(), thresholds);
        // Beyond the local snapshot budget, replay this subinterval exactly.
        const std::size_t n = graph.volume.size();
        constexpr std::size_t budget = 64u * 1024u * 1024u;
        const std::size_t per_unit = sizeof(W) + (positive.enabled() ? sizeof(W) : 0) + 2 * sizeof(int) + 112u;
        const std::size_t bytes = n > (budget - 512) / per_unit ? budget : 512 + n * per_unit;
        max_pending = std::min<std::size_t>(4096, std::max<std::size_t>(2, budget / bytes));
    }
    BranchState<W> start() const {
        Labels labels(original.volume.size());
        std::iota(labels.begin(), labels.end(), 0);
        return BranchState<W>(root, std::move(labels), positive.enabled());
    }
};

template<class W>
struct BranchTask { BranchState<W> state; BranchRange range; };

template<class W>
struct BranchOutput {
    BranchScratch<W> scratch;
    IntervalData result;
    PartitionIndex ids;
    std::vector<W> score_volume;
    explicit BranchOutput(std::size_t n) : scratch(n) {}
};

template<bool share, class W, class Donate>
void scan_branch_work(const BranchInput<W>& input, BranchTask<W> initial,
                      BranchOutput<W>& out, const std::vector<std::size_t>& upper_start, Donate donate) {
    using State = BranchState<W>;
    const auto& original = input.original;
    const auto& total = input.total;
    const auto& root = input.root;
    const auto& thresholds = input.thresholds;
    const auto& positive = input.positive;
    auto& result = out.result;
    auto& scratch = out.scratch;
    auto record = [&](const Labels& membership, const std::string& low, const std::string& high, bool lc, bool rc) {
        auto id = out.ids.try_emplace(membership, static_cast<int>(out.ids.size()) + 1);
        if constexpr (share) {
            if (id.second) {
                out.score_volume.resize(original.volume.size());
                result.numerators.push_back(score_branch_partition(membership, *root, total, upper_start, out.score_volume));
            }
        }
        append(result.segments, id.first->second, low, high, lc, rc);
    };
    std::deque<BranchTask<W>> pending;
    pending.push_back(std::move(initial));
    auto offer_pending = [&] {
        if constexpr (share) {
            // Older siblings usually leave more unexplored work. Move an
            // existing snapshot; the donor continues depth-first at the back.
            while (!pending.empty() && donate(pending.front())) pending.pop_front();
        }
    };
    while (!pending.empty()) {
        auto task = std::move(pending.back());
        pending.pop_back();
        auto& s = task.state;
        auto& range = task.range;
        for (;;) {
            if ((s.unit & 255) == 0) {
                poll_path_interrupt();
                offer_pending();
            }
            if (s.unit == static_cast<int>(s.group.size())) {
                if (s.finish_sweep()) {
                    record(s.labels, range.lo->text, range.hi ? range.hi->text : "Inf", range.lc, range.rc);
                    break;
                }
                continue;
            }
            const int source = s.group[s.unit];
            if (s.first_inherited_sweep && s.level->inherited_singleton[s.unit]) {
                ++result.inheritance_candidates;
                // The final old sweep certified score(u,C) <= 0 separately
                // for every other coarse unit C throughout this branch.
                // A current target is a union of such units, so its score
                // is a sum of nonpositive terms. With zero residual volume
                // the source scores zero and wins all ties, even at a knot.
                if (s.volume[source] == s.level->degree[s.unit]) {
                    ++result.inherited_stays;
                    ++s.unit;
                    continue;
                }
            }
            int saved_winner;
            if (s.cache.domain_winner(s.unit, source, saved_winner)) {
                s.apply(saved_winner);
                continue;
            }
            if (s.level.get() == root.get() &&
                range.lo->floor_resolution >= thresholds[s.unit] &&
                s.volume[source] == s.level->degree[s.unit]) {
                ++result.root_threshold_stays;
                ++s.unit;
                continue;
            }
            if constexpr (std::is_same_v<W, std::uint64_t>) {
                if (!s.inside.empty() && positive.stays(s.unit, s.level->degree[s.unit],
                        s.inside[s.unit], s.volume[source] - s.level->degree[s.unit], range)) {
                    ++result.root_multicell_stays;
                    ++s.unit;
                    continue;
                }
            }
            scratch.collect(s);
            const W& degree = s.level->degree[s.unit];
            s.volume[source] -= degree;
            const bool point = range.point();
            const int first = branch_winner(s, scratch, range.lo, range.lc ? 0 : 1);
            const int last = point ? first : branch_winner(s, scratch, range.hi, range.rc ? 0 : -1);
            if (first == last) {
                s.volume[source] += degree;
                scratch.clear();
                s.cache.remember_domain(s.unit, source, first);
                s.apply(first);
                continue;
            }
            auto pieces = branch_envelope(s, scratch, range, total, first, last);
            s.volume[source] += degree;
            scratch.clear();
            if (pending.size() + pieces.size() > input.max_pending) {
                std::optional<Rational> high;
                if (range.hi) high.emplace(range.hi->rho * total);
                auto old = scan_interval_legacy(original, total, Rational(range.lo->rho * total), high, range.rc);
                for (const auto& seg : old.segments) {
                    if (!range.lc && seg.lower == range.lo->text && seg.lower == seg.upper) continue;
                    const bool lc = seg.left_closed && (range.lc || seg.lower != range.lo->text);
                    record(old.partitions[seg.id - 1], seg.lower, seg.upper, lc, seg.right_closed);
                }
                break;
            }
            for (std::size_t i = pieces.size(); i-- > 1;) {
                State sibling(s);
                sibling.apply(pieces[i].target);
                pending.push_back({std::move(sibling), std::move(pieces[i].range)});
            }
            offer_pending();
            range = std::move(pieces.front().range);
            s.cache.new_domain();
            s.apply(pieces.front().target);
        }
    }
}

#include "shared_scan.h"

inline IntervalData scan_branch_interval(const Network& graph, const Integer& total, const Rational& start,
                                         const std::optional<Rational>& limit, bool include_upper) {
    if (total == 0) return scan_interval_legacy(graph, total, start, limit, include_upper);
    auto lo = std::make_shared<BranchBound>(start / total, total);
    BranchEnd hi;
    if (limit) hi = *limit == start ? lo : std::make_shared<BranchBound>(*limit / total, total);
    const BranchRange domain{lo, hi, true, include_upper && bool(hi)};
    if (total <= std::numeric_limits<std::uint64_t>::max())
        return scan_branch_typed<std::uint64_t>(graph, total, domain);
    return scan_branch_typed<Integer>(graph, total, domain);
}

#endif

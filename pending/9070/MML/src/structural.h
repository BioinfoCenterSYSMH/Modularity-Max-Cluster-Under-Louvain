#ifndef SUNLOUVAINPATH_STRUCTURAL_H
#define SUNLOUVAINPATH_STRUCTURAL_H
#include "row_threshold_fast.h"

// Included inside path.cpp's anonymous namespace, after the generic interval
// scanner. Every subgraph keeps the original integer weights and the same
// total (2W). Its comparisons therefore use the global resolution directly.
Labels canonical_structural_labels(Labels labels) {
    Labels ids(labels.size(), -1);
    int next = 0;
    for (int& label : labels) {
        if (ids[label] < 0) ids[label] = next++;
        label = ids[label];
    }
    return labels;
}

int next_structural_id(std::size_t count) {
    if (count >= static_cast<std::size_t>(std::numeric_limits<int>::max())) {
        throw std::length_error("The number of distinct partitions exceeds R's matrix column limit.");
    }
    return static_cast<int>(count) + 1;
}

#include "residual_certificate.h"
struct PairBreakpoint {
    Rational resolution;
    Integer score_change;
    Labels split_vertices;
};

struct StructuralUnit {
    std::shared_ptr<ResidualStats> residual = std::make_shared<ResidualStats>();
    Labels vertices; // increasing original vertex indices
    Network graph;
    bool matching;
    std::unique_ptr<BranchRootCache> cache;
    Rational tail = 0;
    Integer singleton_score = 0, joined_score = 0;
    Labels joined_labels;
    std::vector<PairBreakpoint> breaks;

    StructuralUnit(Labels members, bool is_matching, AncestorBudget& ancestors)
        : vertices(std::move(members)), graph(0), matching(is_matching),
          cache(is_matching ? nullptr : std::make_unique<BranchRootCache>(ancestors)) {}

    void prepare(const Integer& total) {
        const int n = static_cast<int>(vertices.size());
        if (matching) {
            joined_labels.resize(n);
            std::iota(joined_labels.begin(), joined_labels.end(), 0);
            // At equal weights all independent pairs split at the same
            // resolution. Initially identify each pair by its smaller vertex.
            std::map<Integer, Labels, std::greater<Integer>> groups;
            for (int u = 0; u < n; ++u) {
                if ((u & 1023) == 0) poll_path_interrupt();
                if (graph.adjacency[u].empty()) continue;
                const auto& [v, w] = *graph.adjacency[u].begin();
                if (v > u) {
                    joined_labels[v] = u;
                    groups[w].push_back(v);
                }
            }
            for (auto& [w, vertices_to_split] : groups) {
                const Integer count = vertices_to_split.size();
                const Integer w_squared = w * w;
                joined_score += count * (2 * total * w - 4 * w_squared);
                breaks.push_back({Rational(total, w), count * (2 * w_squared - 2 * total * w),
                                  std::move(vertices_to_split)});
            }
            if (!breaks.empty()) tail = breaks.back().resolution;
            graph = Network(0);
            return;
        }

        // The initial singleton state is locally stationary precisely when
        // r >= total * max_{edges}(w_uv / (d_u*d_v)). A strictly improving
        // move below this bound precludes returning to that initial state.
        // A row has a common d_u, so its maximizing edge also maximizes
        // w_uv / d_v. Reuse that edge for its singleton-stay threshold and
        // for the global tail. This avoids a second traversal of the graph.
        Integer best_w = 0, best_product = 1;
        constexpr auto disabled = std::numeric_limits<std::uint64_t>::max();
        cache->thresholds.resize(n);
        const RowRatioBounds ratio_bounds(graph.volume);
        for (int u = 0; u < n; ++u) {
            if ((u & 255) == 0) poll_path_interrupt();
            const Integer& degree = graph.volume[u];
            singleton_score -= degree * degree;
            if (degree == 0 || graph.adjacency[u].empty()) continue;
            const Integer* winner_w = nullptr;
            const Integer* winner_d = nullptr;
            RowRatioKey winner_key;
            std::uint64_t ratio_hits[3]{};
            if (mml_eng::current && (u % 128 == 0)) {
                mml_eng::position(u + 1, n);
                mml_eng::tick();
            }
            for (const auto& [v, w] : graph.adjacency[u]) {
                const auto key = ratio_bounds.key(w, v);
                RowRatioMethod method = RowRatioMethod::bounds;
                bool had_winner = winner_w != nullptr;
                if (!winner_w || ratio_bounds.greater(key, winner_key, w, graph.volume[v],
                                                     *winner_w, *winner_d, method)) {
                    winner_w = &w;
                    winner_d = &graph.volume[v];
                    winner_key = key;
                }
                if (mml_eng::current && had_winner) ++ratio_hits[static_cast<unsigned>(method)];
            }
            if (mml_eng::current) {
                mml_eng::add(mml_eng::ratio_word, ratio_hits[0]);
                mml_eng::add(mml_eng::ratio_limbs, ratio_hits[1]);
                mml_eng::add(mml_eng::ratio_cpp, ratio_hits[2]);
                if (ratio_hits[2]) mml_eng::example(3, 0, u);
            }
            Integer row_w = *winner_w;
            const Integer& neighbor_degree = *winner_d;
            Integer product = degree * neighbor_degree;
            const Integer ceiling = (total * row_w + product - 1) / product;
            cache->thresholds[u] = ceiling < disabled ? ceiling.convert_to<std::uint64_t>() : disabled;
            if (row_w * best_product > best_w * product) {
                best_w = std::move(row_w);
                best_product = std::move(product);
            }
        }
        tail = Rational(total * best_w, best_product);
    }

    IntervalData scan_matching(const Rational& lower, const std::optional<Rational>& upper,
                               bool include_upper) const {
        Labels labels = joined_labels;
        Integer score = joined_score;
        auto split = [&](const PairBreakpoint& event) {
            for (int v : event.split_vertices) labels[v] = v;
            score += event.score_change;
        };
        auto event = breaks.begin();
        while (event != breaks.end() && event->resolution <= lower) split(*event++);

        IntervalData result;
        std::string start = lower.str();
        auto emit = [&](const std::string& end, bool right_closed) {
            poll_path_interrupt();
            int id = next_structural_id(result.partitions.size());
            result.partitions.push_back(canonical_structural_labels(labels));
            result.numerators.push_back(score);
            result.segments.push_back({id, start, end, true, right_closed});
        };
        for (; event != breaks.end(); ++event) {
            if (upper && (event->resolution > *upper ||
                         (event->resolution == *upper && !include_upper))) break;
            const std::string next = event->resolution.str();
            emit(next, false);
            split(*event);
            start = next;
        }
        emit(upper ? upper->str() : "Inf", upper && include_upper);
        return result;
    }

    IntervalData scan_original(const Integer& total, const Rational& lower,
                      const std::optional<Rational>& upper, bool include_upper) const {
        if (matching) return scan_matching(lower, upper, include_upper);
        if (upper && (*upper < tail || (*upper == tail && !include_upper))) {
            return scan_branch_interval(*cache, graph, total, lower, upper, include_upper);
        }
        IntervalData result;
        if (lower < tail) result = scan_branch_interval(*cache, graph, total, lower, tail, false);
        Labels singleton(vertices.size());
        std::iota(singleton.begin(), singleton.end(), 0);
        const int id = next_structural_id(result.partitions.size());
        result.partitions.push_back(std::move(singleton));
        result.numerators.push_back(singleton_score);
        result.segments.push_back({id, std::max(lower, tail).str(), upper ? upper->str() : "Inf",
                                   true, upper && include_upper});
        return result;
    }
    IntervalData scan(const Integer& total,const Rational& lower,const std::optional<Rational>& upper,bool incl) const {
        if(!residual->flags.enabled || matching || lower>=tail || graph.weights->input_has_diagonal)
            return scan_original(total,lower,upper,incl);
        const Rational hi=upper && *upper<tail?*upper:tail;
        const bool hi_closed=upper && *upper==hi && incl;
        Rational attempt=lower;
        if(lower==0 && hi==tail && hi>0)attempt=tail/2;
        if(attempt>=hi && !(hi_closed && attempt==hi))return scan_original(total,lower,upper,incl);
        IntervalData part;
        if(!residual_cert::solve(graph,total,singleton_score,attempt,hi,hi_closed,*residual,part))
            return scan_original(total,lower,upper,incl);
        std::vector<IntervalData> pieces;
        if(lower<attempt)pieces.push_back(scan_original(total,lower,attempt,false));
        pieces.push_back(std::move(part));
        if(!upper || hi<*upper)pieces.push_back(scan_original(total,hi,upper,incl));
        return merge_intervals(std::move(pieces));
    }
};

class StructuralPlan {
    AncestorBudget ancestors;
    const Integer& total;
    const int cell_count;
    std::size_t edges = 0, branch_edges = 0;
    Labels component_sizes;
    std::vector<StructuralUnit> units;
    Rational tail = 0;

    // All n-by-B global membership output is constructed once per distinct
    // tuple of local partition IDs. Scores sum the local contributions with
    // the common global (2W)^2 denominator.
    IntervalData compose(const std::vector<IntervalData>& paths, const std::optional<Rational>& upper,
                         bool include_upper) const {
        struct Change { std::size_t unit; int id; bool point, right; };
        std::map<Rational, std::vector<Change>> events;
        if (upper && include_upper) events[*upper];
        for (std::size_t c = 0; c < paths.size(); ++c) {
            for (const auto& s : paths[c].segments) {
                events[Rational(s.lower)].push_back({c, s.id, s.left_closed, s.lower != s.upper});
            }
        }

        IntervalData result;
        PartitionIndex combinations;
        for (const auto& path : paths) {
            result.inheritance_candidates += path.inheritance_candidates;
            result.inherited_stays += path.inherited_stays;
            result.root_threshold_stays += path.root_threshold_stays;
            result.root_multicell_stays += path.root_multicell_stays;
        }
        auto global_id = [&](const Labels& ids) {
            auto found = combinations.lower_bound(ids);
            if (found != combinations.end() && found->first == ids) return found->second;
            Labels labels(cell_count);
            Integer score = 0;
            for (std::size_t c = 0; c < paths.size(); ++c) {
                const auto& members = units[c].vertices;
                const auto& local = paths[c].partitions[ids[c] - 1];
                score += paths[c].numerators[ids[c] - 1];
                for (std::size_t i = 0; i < members.size(); ++i) {
                    labels[members[i]] = members[local[i]];
                }
            }
            int id = next_structural_id(result.partitions.size());
            result.partitions.push_back(canonical_structural_labels(std::move(labels)));
            result.numerators.push_back(std::move(score));
            combinations.emplace_hint(found, ids, id);
            return id;
        };
        Labels state(paths.size());
        for (auto it = events.begin(); it != events.end(); ++it) {
            poll_path_interrupt();
            // At a coordinate, a closed singleton segment may be distinct
            // from both neighbouring open segments. Process the point first.
            for (const Change& c : it->second) if (c.point) state[c.unit] = c.id;
            const std::string start = it->first.str();
            append(result.segments, global_id(state), start, start, true, true);
            if (upper && it->first == *upper) break;
            for (const Change& c : it->second) if (c.right) state[c.unit] = c.id;
            auto next = std::next(it);
            const std::string end = next != events.end() ? next->first.str() :
                                    (upper ? upper->str() : "Inf");
            append(result.segments, global_id(state), start, end, false, false);
        }
        return result;
    }

public:
    // The caller lends its newly built graph for an ownership transfer. Map
    // nodes move into ordered subgraphs without allocating a second edge set.
    StructuralPlan(Network& input, const Integer& global_total)
        : ancestors(AncestorBudget::configured_limit()), total(global_total), cell_count(static_cast<int>(input.volume.size())) {
        Labels owner(cell_count, -1), local_index(cell_count);
        std::vector<Labels> members;
        Labels queue;
        int matching_unit = -1;
        for (int u = 0; u < cell_count; ++u) {
            if ((u & 1023) == 0) poll_path_interrupt();
            if (owner[u] >= 0) continue;
            const auto& adjacent = input.adjacency[u];
            const bool pair_or_isolate = adjacent.empty() ||
                (adjacent.size() == 1 && input.adjacency[adjacent.begin()->first].size() == 1);
            if (pair_or_isolate) {
                if (matching_unit < 0) {
                    matching_unit = static_cast<int>(members.size());
                    members.emplace_back();
                }
                owner[u] = matching_unit;
                if (!adjacent.empty()) owner[adjacent.begin()->first] = matching_unit;
                component_sizes.push_back(adjacent.empty() ? 1 : 2);
                continue;
            }
            const int id = static_cast<int>(members.size());
            members.emplace_back();
            queue.assign(1, u);
            owner[u] = id;
            for (std::size_t i = 0; i < queue.size(); ++i) {
                if ((i & 1023) == 0) poll_path_interrupt();
                for (const auto& item : input.adjacency[queue[i]]) {
                    int v = item.first;
                    if (owner[v] < 0) {
                        owner[v] = id;
                        queue.push_back(v);
                    }
                }
            }
            component_sizes.push_back(static_cast<int>(queue.size()));
        }
        std::size_t degree_sum = 0, branch_degree_sum = 0;
        for (int u = 0; u < cell_count; ++u) {
            auto& local = members[owner[u]];
            local_index[u] = static_cast<int>(local.size());
            local.push_back(u);
            degree_sum += input.adjacency[u].size();
            if (owner[u] != matching_unit) branch_degree_sum += input.adjacency[u].size();
        }
        edges = degree_sum / 2;
        branch_edges = branch_degree_sum / 2;
        for (std::size_t i = 0; i < members.size(); ++i) {
            units.emplace_back(std::move(members[i]), static_cast<int>(i) == matching_unit, ancestors);
        }
        if (units.size() == 1) {
            units.front().graph = std::move(input);
        } else {
            for (auto& unit : units) {
                unit.graph = Network(static_cast<int>(unit.vertices.size()));
                unit.graph.weights = input.weights;
            }
            for (int u = 0; u < cell_count; ++u) {
                if ((u & 255) == 0) poll_path_interrupt();
                auto& local = units[owner[u]].graph;
                local.volume[local_index[u]] = std::move(input.volume[u]);
                auto& dest = local.adjacency[local_index[u]];
                auto& src = input.adjacency[u];
                dest = std::move(src);
                // local_index is strictly increasing within each component.
                // Renumbering preserves the original sorted visitation order.
                for (auto& edge : dest.entries) edge.vertex = local_index[edge.vertex];
            }
            input = Network(0);
        }
        for (auto& unit : units) {
            if (mml_eng::current) mml_eng::current->location.component=static_cast<std::size_t>(&unit-units.data())+1;
            mml_eng::Stage stage(mml_eng::component_thresholds);
            unit.prepare(total);
            if (unit.tail > tail) tail = unit.tail;
        }
    }

    IntervalData scan(const Rational& lower, const std::optional<Rational>& upper,
                      bool include_upper) const {
        if (units.size() == 1) {
            if (mml_eng::current) mml_eng::current->location.component=1;
            return units.front().scan(total, lower, upper, include_upper);
        }
        std::vector<IntervalData> paths;
        paths.reserve(units.size());
        for (const auto& unit : units) {
            poll_path_interrupt();
            if (mml_eng::current) mml_eng::current->location.component=static_cast<std::size_t>(&unit-units.data())+1;
            paths.push_back(unit.scan(total, lower, upper, include_upper));
        }
        mml_eng::Stage stage(mml_eng::merge);
        return compose(paths, upper, include_upper);
    }

    IntervalData scan_stable(const Rational& lo,const std::optional<Rational>& hi,bool hc) const{
        if(units.size()==1)return units[0].scan_original(total,lo,hi,hc);
        std::vector<IntervalData> paths;for(const auto&u:units)paths.push_back(u.scan_original(total,lo,hi,hc));
        return compose(paths,hi,hc);
    }
    std::size_t component_count() const { return component_sizes.size(); }
    bool can_branch() const { return !units.empty() && (units.size() > 1 || !units.front().matching); }
    bool small_for_planning() const { return cell_count < 128 || branch_edges < 1024; }
    bool wide_for_planning() const { return total > 0 && boost::multiprecision::msb(total) >= 256; }

    // Sample uniformly spaced undirected-edge ranks in canonical graph order.
    // Exact fractions are only constructed at the sampled ranks. At most one
    // edge visit per undirected adjacency entry, independent of weight precision.
    std::vector<Rational> sample_thresholds(const std::optional<Rational>& limit,
                                            std::size_t& sampled) const {
        constexpr std::size_t budget = 4096;
        const std::size_t count = std::min(branch_edges, budget);
        std::vector<Rational> events;
        events.reserve(count);
        if (count < 2) return events;
        // Ranks floor(j*(M-1)/(count-1)); incremental update avoids overflow.
        const std::size_t step = (branch_edges - 1) / (count - 1);
        const std::size_t remainder = (branch_edges - 1) % (count - 1);
        std::size_t rank = 0, next = 0, carry = 0;
        for (const auto& unit : units) {
            if (unit.matching) continue;
            const Rational& stop = limit && *limit < unit.tail ? *limit : unit.tail;
            for (std::size_t u = 0; u < unit.graph.volume.size(); ++u) {
                if ((u & 255) == 0) poll_path_interrupt();
                const auto& row = unit.graph.adjacency[u];
                for (auto it = row.upper_bound(static_cast<int>(u)); it != row.end(); ++it) {
                    if (rank++ != next) continue;
                    ++sampled;
                    const auto& [v, w] = *it;
                    Rational t(total * w, unit.graph.volume[u] * unit.graph.volume[v]);
                    if (t < stop) events.push_back(std::move(t));
                    if (sampled == count) return events;
                    next += step;
                    carry += remainder;
                    if (carry >= count - 1) { ++next; carry -= count - 1; }
                }
            }
        }
        return events;
    }
    const Rational& singleton_tail() const { return tail; }

    // Evaluation workers have joined before returning to R. Drop both packed
    // and legacy adjacency storage before R allocates the membership output.
    void release_scan_storage() { units.clear(); }

    Rcpp::List metadata(const IntervalData& path) const {
        const char* mode = !edges ? "edgeless" : (units.size() == 1 && units.front().matching) ?
                           "matching" : component_sizes.size() > 1 ? "components" : "connected";
        std::size_t builds = 0, hits = 0, reduced_rows = 0;
        for (const auto& unit : units) if (unit.cache) {
            const auto uses = unit.cache->uses.load(std::memory_order_relaxed);
            if (uses) { ++builds; hits += uses - 1; }
            reduced_rows += unit.cache->reduced_root_rows;
        }
        const char* width = total <= std::numeric_limits<std::uint64_t>::max() ? "uint64" :
            total <= std::numeric_limits<Branch128>::max() ? "uint128" : "arbitrary_precision";
        const auto reverse = ancestors.reverse_edges.accounting();
        unsigned long long c[14]{};
        for(const auto& u:units){const auto& s=*u.residual;c[0]+=s.attempts;c[1]+=s.certified;c[2]+=s.too_large;
            c[3]+=s.uncertain;c[4]+=s.budget;c[5]+=s.traces;c[6]+=s.visits;c[7]+=s.negative;c[8]+=s.blocks;c[9]+=s.vertices;c[10]+=s.boundary_visits;c[11]+=s.boundary_tests;c[12]+=s.conflicts;c[13]+=s.merged_certified;}
        auto rc=Rcpp::List::create(Rcpp::_["attempts"]=double(c[0]),Rcpp::_["certified"]=double(c[1]),
            Rcpp::_["size_fallback"]=double(c[2]),Rcpp::_["certificate_fallback"]=double(c[3]),Rcpp::_["budget_fallback"]=double(c[4]),
            Rcpp::_["certified_traces"]=double(c[5]),Rcpp::_["certified_visits"]=double(c[6]),Rcpp::_["negative_winner_visits"]=double(c[7]),
            Rcpp::_["certified_nontrivial_blocks"]=double(c[8]),Rcpp::_["certified_active_vertices"]=double(c[9]),
            Rcpp::_["explicit_boundary_visits"]=double(c[10]),Rcpp::_["explicit_boundary_tests"]=double(c[11]),
            Rcpp::_["conflicts"]=double(c[12]),Rcpp::_["certified_after_merge"]=double(c[13]));
        const ResidualFlags ctrl=units.empty()?ResidualFlags{}:units.front().residual->flags;
        return Rcpp::List::create(Rcpp::_["mode"] = mode, Rcpp::_["residual_certificate"]=rc,
                                  Rcpp::_["residual_controls"]=Rcpp::List::create(Rcpp::_["master"]=ctrl.enabled,Rcpp::_["external_bound"]=ctrl.external,Rcpp::_["conflict_merge"]=ctrl.merge),
                                  Rcpp::_["integer_mode"] = width,
                                  Rcpp::_["optional_memory"] = ancestors.metadata(),
                                  Rcpp::_["reverse_edge_layout"] = Rcpp::List::create(
                                      Rcpp::_["budget_bytes"] = double(ReverseEdgeBudget::limit),
                                      Rcpp::_["roots"] = double(reverse.first), Rcpp::_["retained_bytes"] = double(reverse.second)),
                                  Rcpp::_["root_builds"] = static_cast<double>(builds),
                                  Rcpp::_["root_reuses"] = static_cast<double>(hits),
                                  Rcpp::_["reduced_root_rows"] = static_cast<double>(reduced_rows),
                                  Rcpp::_["n_components"] = static_cast<int>(component_sizes.size()),
                                  Rcpp::_["component_sizes"] = component_sizes,
                                  Rcpp::_["n_edges"] = static_cast<double>(edges),
                                  Rcpp::_["singleton_tail_start"] = tail.str(),
                                  Rcpp::_["contraction_inheritance"] = true,
                                  Rcpp::_["inheritance_candidates"] = static_cast<double>(path.inheritance_candidates),
                                  Rcpp::_["inherited_stays"] = static_cast<double>(path.inherited_stays),
                                  Rcpp::_["root_threshold_stays"] = static_cast<double>(path.root_threshold_stays),
                                  Rcpp::_["root_multicell_stays"] = static_cast<double>(path.root_multicell_stays));
    }
};

#endif

#ifndef MML_INITIAL_RANGES_H
#define MML_INITIAL_RANGES_H

struct InitialRanges {
    bool automatic;
    std::string strategy;
    std::vector<Rational> cuts;
    std::size_t sampled = 0, eligible = 0, target = 1;
    std::vector<int> events_per_interval;

    Rcpp::CharacterVector cut_text() const {
        Rcpp::CharacterVector text(cuts.size());
        for (std::size_t i = 0; i < cuts.size(); ++i) text[i] = cuts[i].str();
        return text;
    }
    std::vector<Rational> starts() const {
        std::vector<Rational> starts;
        starts.reserve(cuts.size() + 1);
        starts.emplace_back(0);
        starts.insert(starts.end(), cuts.begin(), cuts.end());
        return starts;
    }
    Rcpp::List metadata() const {
        return Rcpp::List::create(Rcpp::_["requested"] = automatic ? "auto" : "manual",
                                  Rcpp::_["strategy"] = strategy,
                                  Rcpp::_["split_points"] = cut_text(),
                                  Rcpp::_["target_intervals"] = static_cast<int>(target),
                                  Rcpp::_["sampled_edges"] = static_cast<int>(sampled),
                                  Rcpp::_["eligible_events"] = static_cast<int>(eligible),
                                  Rcpp::_["events_per_interval"] = events_per_interval);
    }
};

inline InitialRanges initial_ranges(const StructuralPlan& plan, const Rcpp::CharacterVector& points,
                                    const std::optional<Rational>& limit, int workers, bool empty) {
    const bool automatic = points.size() == 1 && !Rcpp::CharacterVector::is_na(points[0]) &&
        Rcpp::as<std::string>(points[0]) == "auto";
    InitialRanges result;
    result.automatic = automatic;
    if (!automatic) {
        result.strategy = "manual";
        result.cuts = interior_splits(points, limit);
        result.target = result.cuts.size() + 1;
        return result;
    }

    const unsigned hardware = std::max(1u, std::thread::hardware_concurrency());
    const unsigned usable = std::min(hardware, static_cast<unsigned>(workers));
    if (empty) result.strategy = "empty";
    else if (limit && *limit == 0) result.strategy = "point";
    else if (!plan.can_branch()) result.strategy = "structural";
    else if (usable == 1) result.strategy = "serial";
    else if (plan.small_for_planning()) result.strategy = "small_graph";
    else if (plan.wide_for_planning()) result.strategy = "wide_weights";
    else {
        // Initial ranges independently replay the common singleton prefix.
        // A small number of roots limits duplicated work and instances of the
        // graph caches. Additional workers receive live children from the pool.
        result.target = std::min(usable, 16u);
        auto events = plan.sample_thresholds(limit, result.sampled);
        result.eligible = events.size();
        std::sort(events.begin(), events.end());
        const std::size_t groups = std::min(events.size(), result.target);
        for (std::size_t i = 1; i < groups; ++i) {
            const auto& cut = events[i * events.size() / groups];
            if (cut > events.front() && (result.cuts.empty() || result.cuts.back() != cut))
                result.cuts.push_back(cut);
        }
        result.strategy = result.cuts.empty() ? (events.empty() ? "no_interior_events" : "tied_events")
                                              : "edge_threshold_quantiles";
        auto start = events.begin();
        for (const auto& cut : result.cuts) {
            auto end = std::lower_bound(start, events.end(), cut);
            result.events_per_interval.push_back(static_cast<int>(end - start));
            start = end;
        }
        result.events_per_interval.push_back(static_cast<int>(events.end() - start));
    }
    if (empty) result.target = 0;
    return result;
}
#endif

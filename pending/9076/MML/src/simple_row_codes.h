#ifndef MML_SIMPLE_ROW_CODES_H
#define MML_SIMPLE_ROW_CODES_H

// Original-level only. A contracted edge is a sum rather than a dictionary
// entry. Rows share a common weight table and optionally divide their move
// scores by a positive common factor. Total degrees used by other rows, Q
// and contraction retain the graph's original units.
struct CompactWideRoot {
    struct Row {
        Labels neighbors;
        std::vector<std::uint8_t> codes;
        std::vector<std::uint64_t> quotient;
        Branch128 divisor = 1;
        std::uint64_t degree = 0;
    };
    std::vector<Branch128> weights;
    std::vector<Row> rows;
    std::size_t reduced = 0;
    std::unique_ptr<ReverseEdgeLayout> reverse;

    CompactWideRoot(const Network& network, ReverseEdgeBudget& table_budget) {
        std::map<Branch128, unsigned> lookup;
        for (const auto& edges : network.adjacency) {
            poll_path_interrupt();
            for (const auto& edge : edges) {
                const auto w = edge.second.convert_to<Branch128>();
                auto inserted = lookup.try_emplace(w, static_cast<unsigned>(weights.size()));
                if (inserted.second) {
                    if (weights.size() == 256) { weights.clear(); return; }
                    weights.push_back(w);
                }
            }
        }
        rows.resize(network.adjacency.size());
        for (std::size_t u = 0; u < rows.size(); ++u) {
            if ((u & 255) == 0) poll_path_interrupt();
            const auto& edges = network.adjacency[u];
            auto& row = rows[u];
            row.neighbors.reserve(edges.size());
            row.codes.reserve(edges.size());
            bool used[256]{};
            auto degree = network.volume[u].convert_to<Branch128>();
            Branch128 divisor = degree;
            for (const auto& [v, w] : edges) {
                const unsigned code = lookup.at(w.convert_to<Branch128>());
                row.neighbors.push_back(v);
                row.codes.push_back(static_cast<std::uint8_t>(code));
                if (used[code]) continue;
                used[code] = true;
                if (divisor > 1) divisor = boost::multiprecision::gcd(divisor, weights[code]);
            }
            if (divisor == 0 || degree / divisor > std::numeric_limits<std::uint64_t>::max()) continue;
            row.divisor = divisor;
            row.degree = static_cast<std::uint64_t>(degree / divisor);
            row.quotient.resize(weights.size());
            for (std::size_t code = 0; code < weights.size(); ++code)
                if (used[code]) row.quotient[code] = static_cast<std::uint64_t>(weights[code] / divisor);
            ++reduced;
        }
        reverse = ReverseEdgeLayout::build(rows, weights.size(), table_budget);
    }
};

#endif

#ifndef MML_SIMPLE_PACKED_SCORE_H
#define MML_SIMPLE_PACKED_SCORE_H

// Score on the immutable input level. Its rows are copied in increasing
// neighbour order from the original graph, even when it is one component.
template<class W>
std::vector<std::size_t> upper_edge_offsets(const BranchLevel<W>& input) {
    const std::size_t n = input.degree.size();
    std::vector<std::size_t> upper_start(n);
    for (std::size_t u = 0; u < n; ++u) {
        const auto& row = input.adjacency[u];
        const auto first = std::upper_bound(row.begin(), row.end(), static_cast<int>(u),
            [](int vertex, const auto& edge) { return vertex < edge.first; });
        upper_start[u] = static_cast<std::size_t>(first - row.begin());
    }

    return upper_start;
}

template<class W>
Integer score_branch_partition(const Labels& labels, const BranchLevel<W>& input,
                               const Integer& total, const std::vector<std::size_t>& upper_start,
                               std::vector<W>& volume) {
    using Product = std::conditional_t<std::is_same_v<W, std::uint64_t>,
                                       boost::multiprecision::uint128_t, Integer>;
    const Product total_degree = branch_weight<W>(total);
    const std::size_t n = input.degree.size();
    poll_path_interrupt();
    std::fill(volume.begin(), volume.end(), W(0));
    W internal = 0;
    for (std::size_t u = 0; u < n; ++u) {
        const int group = labels[u];
        volume[group] += input.degree[u];
        const auto& row = input.adjacency[u];
        for (std::size_t i = upper_start[u]; i < row.size(); ++i) {
            const auto& [v, weight] = row[i];
            if (labels[v] == group) internal += weight;
        }
    }
    // Both nonnegative terms fit in B^2 where B is total_degree.
    // Convert before subtraction because the numerator may be negative.
    Product squared = 0;
    for (const W& v : volume) squared += Product(v) * v;
    const Product observed = 2 * total_degree * internal;
    return Integer(observed) - Integer(squared);
}

template<class W>
void score_branch_partitions(IntervalData& result, const BranchLevel<W>& input,
                             const Integer& total) {
    const auto upper_start = upper_edge_offsets(input);
    std::vector<W> volume(input.degree.size());
    result.numerators.reserve(result.partitions.size());
    for (const Labels& labels : result.partitions) {
        result.numerators.push_back(score_branch_partition(labels, input, total, upper_start, volume));
    }
}

#endif

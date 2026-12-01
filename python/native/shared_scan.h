#ifndef MML_SHARED_SCAN_H
#define MML_SHARED_SCAN_H

// A worker's DFS can leave holes where it donated siblings. Interleave the
// independently recorded segments in exact resolution order, assigning a
// partition ID at its first appearance. At a shared lower endpoint the
// singleton (closed) precedes the open right-hand interval.
inline IntervalData merge_branch_outputs(std::vector<IntervalData> blocks) {
    struct Entry { Rational lower; std::size_t block, segment; bool closed; };
    std::vector<Entry> order;
    std::vector<std::vector<int>> ids(blocks.size());
    IntervalData path;
    for (std::size_t i = 0; i < blocks.size(); ++i) {
        auto& block = blocks[i];
        ids[i].resize(block.partitions.size());
        path.inheritance_candidates += block.inheritance_candidates;
        path.inherited_stays += block.inherited_stays;
        path.root_threshold_stays += block.root_threshold_stays;
        path.root_multicell_stays += block.root_multicell_stays;
        for (std::size_t j = 0; j < block.segments.size(); ++j) {
            const auto& seg = block.segments[j];
            order.push_back({Rational(seg.lower), i, j, seg.left_closed});
        }
    }
    std::sort(order.begin(), order.end(), [](const Entry& a, const Entry& b) {
        if (a.lower != b.lower) return a.lower < b.lower;
        return a.closed > b.closed;
    });
    PartitionIndex index;
    for (const auto& entry : order) {
        auto& block = blocks[entry.block];
        const auto& seg = block.segments[entry.segment];
        const std::size_t local = seg.id - 1;
        int& id = ids[entry.block][local];
        if (!id) {
            auto inserted = index.try_emplace(std::move(block.partitions[local]), static_cast<int>(index.size()) + 1);
            id = inserted.first->second;
            if (inserted.second) path.numerators.push_back(std::move(block.numerators[local]));
        }
        append(path.segments, id, seg.lower, seg.upper, seg.left_closed, seg.right_closed);
    }
    path.partitions = take_partitions(index);
    return path;
}

template<class W>
class SharedBranchScan : public std::enable_shared_from_this<SharedBranchScan<W>> {
    using Task = BranchTask<W>;
    mml_branch_pool::Pool& pool;
    BranchInput<W> input;
    std::vector<std::size_t> upper_start;
    // One writer per slot. Sibling snapshots share only immutable graph and
    // bound objects. Mutable move caches and all scratch remain worker-local.
    std::vector<std::unique_ptr<BranchOutput<W>>> outputs;
    std::atomic<std::size_t> outstanding{0};

    void work(Task task) {
        auto& out = outputs[mml_branch_pool::worker_id];
        if (!out) out = std::make_unique<BranchOutput<W>>(input.original.volume.size());
        auto donate = [&](Task& sibling) {
            return pool.offer([&] {
                auto owner = this->shared_from_this();
                auto child = std::make_shared<Task>(std::move(sibling));
                outstanding.fetch_add(1);
                return [owner = std::move(owner), child = std::move(child)] {
                    owner->work(std::move(*child));
                    owner->pool.complete(owner->outstanding);
                };
            });
        };
        scan_branch_work<true>(input, std::move(task), *out, upper_start, donate);
    }

public:
    SharedBranchScan(mml_branch_pool::Pool& workers, const Network& graph, const Integer& total)
        : pool(workers), input(graph, total), upper_start(upper_edge_offsets(*input.root)), outputs(workers.size()) {}

    IntervalData run(const BranchRange& domain) {
        work(Task{input.start(), domain});
        pool.join_group(outstanding);
        std::vector<IntervalData> blocks;
        for (auto& out : outputs) if (out) {
            out->result.partitions = take_partitions(out->ids);
            blocks.push_back(std::move(out->result));
            out.reset();
        }
        // Even a single worker's DFS order can differ from resolution order
        // after it picks up a job it previously donated.
        return merge_branch_outputs(std::move(blocks));
    }
};

template<class W>
IntervalData scan_branch_typed(const Network& original, const Integer& total, const BranchRange& domain) {
    if (auto* pool = mml_branch_pool::current) {
        return std::make_shared<SharedBranchScan<W>>(*pool, original, total)->run(domain);
    }
    const BranchInput<W> input(original, total);
    BranchOutput<W> out(original.volume.size());
    scan_branch_work<false>(input, BranchTask<W>{input.start(), domain}, out, {},
                            [](BranchTask<W>&) { return false; });
    out.result.partitions = take_partitions(out.ids);
    score_branch_partitions(out.result, *input.root, total);
    return std::move(out.result);
}
#endif

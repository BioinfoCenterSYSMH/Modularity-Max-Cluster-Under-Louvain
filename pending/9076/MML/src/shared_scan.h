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

// One cache belongs to one component in one StructuralPlan. Its graph and
// global total are constant, so every resolution interval selects the same W.
template<class W>
struct PreparedBranchRoot {
    BranchInput<W> input;
    std::vector<std::size_t> upper_start;

    PreparedBranchRoot(const Network& graph, const Integer& total,
                       const std::vector<std::uint64_t>& thresholds, AncestorBudget& ancestors)
        : input(graph, total, thresholds, ancestors), upper_start(upper_edge_offsets(*input.root)) {}
};

class BranchRootCache {
    AncestorBudget& ancestors;
    std::once_flag initialize;
    std::shared_ptr<const void> prepared;
public:
    explicit BranchRootCache(AncestorBudget& budget) : ancestors(budget) {}
    std::atomic<std::size_t> uses{0};
    std::size_t reduced_root_rows = 0;
    std::vector<std::uint64_t> thresholds;

    template<class W>
    const PreparedBranchRoot<W>& get(const Network& graph, const Integer& total) {
        mml_eng::add(mml_eng::root_cache_lookups);
        mml_eng::Stage wait_stage(mml_eng::root_cache_wait);
        std::call_once(initialize, [&] {
            mml_eng::Stage build_stage(mml_eng::root_prepare);
            mml_eng::add(mml_eng::root_cache_builds);
            auto root = std::make_shared<const PreparedBranchRoot<W>>(graph, total, thresholds, ancestors);
            if constexpr (std::is_same_v<W, Branch128>)
                reduced_root_rows = root->input.root->reduced_rows;
            prepared = std::move(root);
        });
        uses.fetch_add(1, std::memory_order_relaxed);
        return *static_cast<const PreparedBranchRoot<W>*>(prepared.get());
    }
};

template<class W>
class SharedBranchScan : public std::enable_shared_from_this<SharedBranchScan<W>> {
    using Task = BranchTask<W>;
    mml_branch_pool::Pool& pool;
    const PreparedBranchRoot<W>& prepared;
    int journal_root=journal::root,journal_unit=journal::unit;
    const mml_eng::Origin provenance=mml_eng::origin();
    // One writer per slot. Sibling snapshots share only immutable graph and
    // bound objects. Mutable move caches and all scratch remain worker-local.
    std::vector<std::unique_ptr<BranchOutput<W>>> outputs;
    std::atomic<std::size_t> outstanding{0};

    void work(Task task) {
        mml_eng::WorkLocation provenance_scope(provenance);
        journal::Loc journal_scope(journal_root,journal_unit);
        auto& out = outputs[mml_branch_pool::worker_id];
        if (!out) out = std::make_unique<BranchOutput<W>>(prepared.input.original.volume.size());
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
        scan_branch_work<true>(prepared.input, std::move(task), *out, prepared.upper_start, donate);
        if(journal::on){journal::event("work_end");journal::flush();}
    }

public:
    SharedBranchScan(mml_branch_pool::Pool& workers, const PreparedBranchRoot<W>& root)
        : pool(workers), prepared(root), outputs(workers.size()) {}

    IntervalData run(const BranchRange& domain) {
        work(Task{prepared.input.start(true), domain});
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
IntervalData scan_branch_typed(BranchRootCache& cache, const Network& original, const Integer& total,
                               const BranchRange& domain) {
    const auto& prepared = cache.get<W>(original, total);
    if (auto* pool = mml_branch_pool::current) {
        return std::make_shared<SharedBranchScan<W>>(*pool, prepared)->run(domain);
    }
    const auto& input = prepared.input;
    BranchOutput<W> out(original.volume.size());
    scan_branch_work<false>(input, BranchTask<W>{input.start(), domain}, out, {},
                            [](BranchTask<W>&) { return false; });
    out.result.partitions = take_partitions(out.ids);
    score_branch_partitions(out.result, *input.root, total);
    return std::move(out.result);
}
#endif

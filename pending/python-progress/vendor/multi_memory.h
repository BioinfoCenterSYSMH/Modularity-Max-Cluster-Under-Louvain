#ifndef MML_MULTI_MEMORY_H
#define MML_MULTI_MEMORY_H

// Each parked non-leading lane keeps this group's optional memory reservation
// until it is taken by a worker or destroyed. Active lanes use the base budget.
class MultiGroupHold {
    AncestorBudget& shared;
    AncestorLease states;
    std::vector<std::unique_ptr<AncestorLease>> boundaries;
public:
    MultiGroupHold(AncestorBudget& pool, std::size_t bytes)
        : shared(pool), states(pool, bytes, nullptr) {}
    explicit operator bool() const { return static_cast<bool>(states); }
    bool retain(const std::vector<BranchPiece>* options, std::size_t count) {
        AncestorBytes bytes;
        for (std::size_t lane = 0; lane < count; ++lane) {
            const auto& pieces = options[lane];
            if (pieces.size() < 2) continue;
            for (std::size_t i = 1; i < pieces.size(); ++i)
                charge_endpoint(bytes, pieces[i].range.lo);
        }
        if (!bytes.value()) return true;
        auto lease = std::make_unique<AncestorLease>(shared, bytes.value(), nullptr);
        if (!*lease) return false;
        boundaries.push_back(std::move(lease));
        return true;
    }
};
#endif

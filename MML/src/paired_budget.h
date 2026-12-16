#ifndef MML_PAIRED_BUDGET_H
#define MML_PAIRED_BUDGET_H

// A parked sibling can retain the rows built during its paired walk. Transfer
// this credit with the sibling, then release it when that job becomes active.
class MultiGroupHold;
class JoinRowBudget {
    std::shared_ptr<MultiGroupHold> group;
    AncestorBudget& pool;
    std::size_t unused = 0;
    std::vector<std::unique_ptr<AncestorLease>> grants;
public:
    void retain_group(std::shared_ptr<MultiGroupHold> hold) { group=std::move(hold); }
    explicit JoinRowBudget(AncestorBudget& pool) : pool(pool) {}
    bool reserve(std::size_t neighbors, std::size_t item, std::size_t edits, std::size_t edit_item) {
        AncestorBytes bytes;
        bytes.allocation(neighbors, item);
        bytes.allocation(edits, edit_item);
        const auto wanted = bytes.value();
        if (unused < wanted) {
            const auto block = std::max<std::size_t>(1024 * 1024, wanted);
            auto grant = std::make_unique<AncestorLease>(pool, block, nullptr);
            if (!*grant) return false;
            grants.push_back(std::move(grant));
            unused = block;
        }
        unused -= wanted;
        return true;
    }
};
#endif

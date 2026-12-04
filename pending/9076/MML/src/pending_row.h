#ifndef MML_PENDING_ROW_H
#define MML_PENDING_ROW_H

template<class W>
struct PendingRowScratch {
    std::vector<int> position;
    std::array<std::pair<int,W>,32> fresh;
};

// Update a packed row in exactly the order of collect(). The original
// positive slots stay in place until every edit is applied. New destinations
// can receive and lose edges before the final row is committed.
template<class W, class Edits>
unsigned update_pending_row(std::vector<std::pair<int,W>>& sums, int source, const Edits& edits,
                            PendingRowScratch<W>& scratch, std::size_t groups) {
    auto& pos = scratch.position;
    auto& fresh = scratch.fresh;
    if (edits.size() > fresh.size()) throw std::logic_error("MML pending row exceeds its journal bound");
    if (pos.size() < groups) pos.resize(groups,-1);
    const int initial = static_cast<int>(sums.size());
    int added = 0;
    for (int i=0; i<initial; ++i) pos[sums[i].first]=i;
    auto locate = [&](int group) {
        const int at = pos[group];
        if (at < 0) return -1;
        if (at < initial) return sums[at].first == group ? at : -1;
        return at-initial < added && fresh[at-initial].first == group ? at : -1;
    };
    auto weight = [&](int at) -> W& {
        return at < initial ? sums[at].second : fresh[at-initial].second;
    };
    bool old_zero = false;
    for (const auto& delta : edits) {
        const int from = locate(delta.from);
        int to = locate(delta.to);
        if (to < 0) {
            to = initial+added;
            pos[delta.to] = to;
            fresh[added++] = {delta.to,0};
        }
        if (from >= 0) {
            W& previous = weight(from);
            previous -= delta.weight;
            old_zero |= from < initial && previous == 0;
        } else if (delta.weight != 0) {
            throw std::logic_error("MML pending row lost a positive source");
        }
        weight(to) += delta.weight;
    }
    const int source_slot = locate(source);
    if (source_slot > 0 && source_slot < initial && sums[source_slot].second != 0)
        std::rotate(sums.begin(),sums.begin()+source_slot,sums.begin()+source_slot+1);
    if (old_zero)
        sums.erase(std::remove_if(sums.begin(),sums.end(),[](const auto& p){return p.second == 0;}),sums.end());
    int new_source = -1;
    for (int i=0; i<added; ++i) {
        if (fresh[i].second == 0) continue;
        if (initial+i == source_slot) new_source = static_cast<int>(sums.size());
        sums.push_back(fresh[i]);
    }
    if (new_source > 0)
        std::rotate(sums.begin(),sums.begin()+new_source,sums.begin()+new_source+1);
    return static_cast<unsigned>(added);
}
#endif

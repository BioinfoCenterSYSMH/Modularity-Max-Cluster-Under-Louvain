#ifndef MML_EQUAL_INTERCEPT_H
#define MML_EQUAL_INTERCEPT_H

// One reusable table per worker. A stamp makes old entries disappear without
// a table clear per node. Hash collisions are checked against the exact link
// sum of the current representative. Group IDs never participate in the key.
class EqualInterceptScratch {
    struct Slot { std::uint32_t stamp = 0; int position = 0; };
    std::vector<Slot> table;
    Labels kept;
    std::uint32_t stamp = 0;

    template<class W>
    static std::uint64_t hash(const W& w) {
        std::uint64_t h = static_cast<std::uint64_t>(w);
        if constexpr (std::is_same_v<W, Branch128>)
            h ^= static_cast<std::uint64_t>(w >> 64) * 0x9e3779b97f4a7c15ULL;
        h ^= h >> 33;
        h *= 0xff51afd7ed558ccdULL;
        return h ^ (h >> 33);
    }

    // Tokens are group IDs in an expanded row, offsets in a clean row.
    // Kept tokens and the exact key always use the same immutable input.
    template<class W, class At, class Group, class Weight>
    const Labels* select_tokens(std::size_t n, int source_token, const std::vector<W>& volume,
                                At at, Group group, Weight weight) {
        if (n < 64 || n > table.max_size()/4) return nullptr;
        mml_eng::add(mml_eng::bucket_checked_rows);
        if (table.size()/2 < n) {
            std::size_t capacity = 128;
            while (capacity/2 < n) capacity *= 2;
            table.resize(capacity);
            kept.reserve(capacity/2);
        }
        if (++stamp == 0) {
            for (auto& slot : table) slot.stamp = 0;
            ++stamp;
        }
        kept.clear();
        kept.push_back(source_token);
        const std::size_t mask = table.size()-1;
        auto add = [&](int t) {
            if (t == source_token) return false;
            const W& key = weight(t);
            std::size_t i = hash(key) & mask;
            for (;;) {
                Slot& slot = table[i];
                if (slot.stamp != stamp) {
                    slot.stamp = stamp;
                    slot.position = static_cast<int>(kept.size());
                    kept.push_back(t);
                    return false;
                }
                int& rep = kept[slot.position];
                if (weight(rep) == key) {
                    // For r > 0 and positive degree, equal intercepts select
                    // minimum volume; identical lines among non-source groups
                    // use the original smaller-ID tie rule. Source stays in
                    // kept[0] to retain its priority over exactly tied groups.
                    const int id = group(t), incumbent = group(rep);
                    if (volume[id] < volume[incumbent] || (volume[id] == volume[incumbent] && id < incumbent))
                        rep = t;
                    return true;
                }
                i = (i+1) & mask;
            }
        };
        // Sample first to avoid hashing an entire row with unique weights.
        // These entries stay in the table and are processed only once.
        constexpr std::size_t sample = 16;
        unsigned duplicates = 0;
        for (std::size_t j=n-sample; j<n; ++j) duplicates += add(at(j));
        if (duplicates < 3) return nullptr;
        for (std::size_t j=0; j<n-sample; ++j) add(at(j));
        mml_eng::add(mml_eng::bucket_rows);
        mml_eng::add(mml_eng::bucket_offered,n);
        mml_eng::add(mml_eng::bucket_retained,kept.size());
        return &kept;
    }
public:
    template<class W>
    const Labels& select(const Labels& targets, const std::vector<W>& links,
                         const std::vector<W>& volume, int source) {
        const auto* reduced = select_tokens(targets.size(), source, volume,
            [&](std::size_t j){ return targets[j]; }, [](int t){ return t; },
            [&](int t) -> const W& { return links[t]; });
        return reduced ? *reduced : targets;
    }

    template<class W>
    const Labels* select_clean(const std::vector<std::pair<int,W>>& sums, int source_pos,
                               const std::vector<W>& volume) {
        // Reproduce the expanded row order for sampling: source, then all
        // positive entries except the source in their original sequence.
        const std::size_t n = sums.size() + (source_pos < 0);
        auto token = [source_pos](std::size_t j) {
            if (j == 0) return source_pos;
            const int i = static_cast<int>(j-1);
            return i + (source_pos >= 0 && i >= source_pos);
        };
        return select_tokens(n, source_pos, volume,token,
            [&](int i){ return sums[i].first; }, [&](int i) -> const W& { return sums[i].second; });
    }
};
#endif

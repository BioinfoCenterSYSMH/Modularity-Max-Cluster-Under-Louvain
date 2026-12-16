#ifndef MML_REVERSE_EDGE_LAYOUT_H
#define MML_REVERSE_EDGE_LAYOUT_H

// Original graphs may share these immutable lookup tables among all workers.
// This separate graph-storage allowance includes tables currently being built.
class ReverseEdgeGrant;
class ReverseEdgeBudget {
    friend class ReverseEdgeGrant;
    mutable std::mutex mutex_;
    std::size_t used_ = 0;
    std::size_t ready_ = 0;
public:
    static constexpr std::size_t limit = 96u * 1024u * 1024u;
    std::pair<std::size_t,std::size_t> accounting() const {
        std::lock_guard<std::mutex> lock(mutex_);
        return {ready_,used_};
    }
};

class ReverseEdgeGrant {
    ReverseEdgeBudget* pool_ = nullptr;
    std::size_t bytes_ = 0;
    bool ready_ = false;
public:
    ReverseEdgeGrant(ReverseEdgeBudget& pool, std::size_t amount) {
        std::lock_guard<std::mutex> lock(pool.mutex_);
        if (amount > ReverseEdgeBudget::limit - pool.used_) return;
        pool.used_ += amount; pool_ = &pool; bytes_ = amount;
    }
    ReverseEdgeGrant(const ReverseEdgeGrant&) = delete;
    ReverseEdgeGrant& operator=(const ReverseEdgeGrant&) = delete;
    ReverseEdgeGrant(ReverseEdgeGrant&& previous) noexcept
        : pool_(previous.pool_), bytes_(previous.bytes_), ready_(previous.ready_) { previous.pool_ = nullptr; }
    explicit operator bool() const { return pool_ != nullptr; }
    bool retain(std::size_t actual) {
        if (!pool_ || actual > bytes_) return false;
        std::lock_guard<std::mutex> lock(pool_->mutex_);
        pool_->used_ -= bytes_ - actual; bytes_ = actual;
        ++pool_->ready_; ready_ = true;
        return true;
    }
    ~ReverseEdgeGrant() {
        if (!pool_) return;
        std::lock_guard<std::mutex> lock(pool_->mutex_);
        pool_->used_ -= bytes_;
        if (ready_) --pool_->ready_;
    }
};

class ReverseEdgeLayout {
    struct Entry {
        std::uint64_t quotient;          // Positive for reduced rows; zero selects the full original weight.
        std::uint8_t twice_pending_cap;  // Preserves min(32, neighbour_count / 2).
    };
    static constexpr std::size_t palette_limit = 32768;
    static constexpr std::size_t minimum_edges = 4096; // directed
    ReverseEdgeGrant storage_;
    std::vector<Entry> entries_;
    std::vector<std::uint8_t> indices8_;
    std::vector<std::uint16_t> indices16_;
    std::vector<std::size_t> offsets_;
    static std::size_t hash(std::uint64_t value, unsigned cap) {
        std::uint64_t x = value ^ (std::uint64_t(cap) * UINT64_C(0x9e3779b97f4a7c15));
        x ^= x >> 30; x *= UINT64_C(0xbf58476d1ce4e5b9);
        x ^= x >> 27; x *= UINT64_C(0x94d049bb133111eb);
        return static_cast<std::size_t>(x ^ (x >> 31));
    }
    template<class Rows>
    bool fill(const Rows& rows, std::size_t types, std::size_t directed, std::size_t capacity) {
        offsets_.reserve(rows.size());
        entries_.reserve(capacity);
        {
            std::vector<std::uint16_t> by_vertex(rows.size() * types);
            std::size_t bucket_count = 2;
            while (bucket_count < 2 * capacity) bucket_count *= 2;
            std::vector<std::uint32_t> buckets(bucket_count, 0);
            for (std::size_t v=0; v<rows.size(); ++v) {
                if ((v & 255u) == 0) poll_path_interrupt();
                const auto& row = rows[v];
                const auto cap = static_cast<unsigned>(2 * std::min<std::size_t>(32, row.codes.size()/2));
                for (std::size_t code=0; code<types; ++code) {
                    const std::uint64_t weight = row.quotient.empty() ? 0 : row.quotient[code];
                    auto at = hash(weight,cap) & (bucket_count-1);
                    while (buckets[at]) {
                        const auto& entry = entries_[buckets[at]-1];
                        if (entry.quotient == weight && entry.twice_pending_cap == cap) break;
                        at = (at+1) & (bucket_count-1);
                    }
                    if (!buckets[at]) {
                        if (entries_.size() == capacity) return false;
                        entries_.push_back({weight,static_cast<std::uint8_t>(cap)});
                        buckets[at] = static_cast<std::uint32_t>(entries_.size());
                    }
                    by_vertex[v*types+code] = static_cast<std::uint16_t>(buckets[at]-1);
                }
            }
            const bool small = entries_.size() <= 256;
            if (small) indices8_.reserve(directed); else indices16_.reserve(directed);
            for (std::size_t u=0; u<rows.size(); ++u) {
                if ((u & 255u) == 0) poll_path_interrupt();
                const auto& row = rows[u];
                offsets_.push_back(small ? indices8_.size() : indices16_.size());
                for (std::size_t i=0; i<row.codes.size(); ++i) {
                    const auto id = by_vertex[std::size_t(row.neighbors[i])*types + row.codes[i]];
                    if (small) indices8_.push_back(static_cast<std::uint8_t>(id)); else indices16_.push_back(id);
                }
            }
        }
        const std::size_t retained = sizeof(*this) + 512 + entries_.capacity()*sizeof(Entry) +
            offsets_.capacity()*sizeof(std::size_t) + indices8_.capacity() + indices16_.capacity()*sizeof(std::uint16_t);
        return storage_.retain(retained);
    }
    template<class Row,class Weights,class Index,class Edit>
    void visit(const Row& row, const Weights& weights, const Index* indices, Edit& edit) const {
        for (std::size_t i=0; i<row.codes.size(); ++i) {
            const auto& entry = entries_[indices[i]];
            const auto& raw = weights[row.codes[i]];
            const int v = row.neighbors[i];
            if (entry.quotient) edit(v,raw,entry.quotient,entry.twice_pending_cap);
            else edit(v,raw,raw,entry.twice_pending_cap);
        }
    }
public:
    template<class Row,class Weights,class Visit,class Index>
    void deferred_row(const Row& row,const Weights& ws,Visit& visit,const Index* ids) const {
        for(std::size_t j=0;j<row.codes.size();++j){
            const auto& raw=ws[row.codes[j]];
            visit(row.neighbors[j],raw,[&](const auto& put) {
                const auto& e=entries_[ids[j]]; const std::size_t cap=e.twice_pending_cap/2;
                return e.quotient ? put(e.quotient,cap) : put(raw,cap);
            });
        }
    }
    template<class Row,class Weights,class Visit>
    void deferred(std::size_t u,const Row& row,const Weights& ws,Visit visit) const {
        if(row.codes.empty())return;
        if(indices8_.empty()) deferred_row(row,ws,visit,indices16_.data()+offsets_[u]);
        else deferred_row(row,ws,visit,indices8_.data()+offsets_[u]);
    }
    explicit ReverseEdgeLayout(ReverseEdgeGrant&& grant) : storage_(std::move(grant)) {}
    template<class Rows>
    static std::unique_ptr<ReverseEdgeLayout> build(const Rows& rows, std::size_t types, ReverseEdgeBudget& pool) {
        constexpr auto limit = ReverseEdgeBudget::limit;
        if (types == 0 || types > 256 || rows.size() > limit / sizeof(std::uint16_t) / types) return {};
        const auto cells = rows.size() * types;
        std::size_t directed = 0;
        for (const auto& row : rows) {
            if (row.codes.size() > limit/sizeof(std::uint16_t)-directed) return {};
            directed += row.codes.size();
        }
        if (directed < minimum_edges) return {};
        const auto capacity = std::min(cells,palette_limit);
        // Checks use the graph cap, so all succeeding products fit size_t (including on 32-bit builds).
        if (rows.size() > limit / sizeof(std::size_t)) return {};
        std::size_t requested = sizeof(ReverseEdgeLayout) + 1024;
        for (const auto n : {directed*sizeof(std::uint16_t), cells*sizeof(std::uint16_t),
            rows.size()*sizeof(std::size_t), capacity*sizeof(Entry), 4*capacity*sizeof(std::uint32_t)}) {
            if (n > limit - requested) return {};
            requested += n;
        }
        ReverseEdgeGrant grant(pool,requested);
        if (!grant) return {};
        try {
            auto result = std::make_unique<ReverseEdgeLayout>(std::move(grant));
            if (result->fill(rows,types,directed,capacity)) return result;
        } catch (const std::bad_alloc&) {
            // These rows are an optional representation. The original exact rows exist already.
        }
        return {};
    }
    template<class Row,class Weights,class Edit>
    void edited_neighbors(std::size_t u, const Row& row, const Weights& weights, Edit& edit) const {
        if (row.codes.empty()) return;
        if (indices8_.empty()) visit(row,weights,indices16_.data()+offsets_[u],edit);
        else visit(row,weights,indices8_.data()+offsets_[u],edit);
    }
};
#endif

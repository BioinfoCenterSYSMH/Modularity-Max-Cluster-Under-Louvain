// Network rows are immutable during the scan. Edges sharing a weight refer
// to one exact integer. Positive coalesced/contracted sums use stable storage.
struct WeightPool {
    bool input_has_diagonal = false; // shared by all components; immutable during scans
    std::vector<Integer> primary;
    std::deque<Integer> sums;
};

struct Neighbours {
    struct Entry { int vertex; const Integer* weight; };
    using Storage = std::vector<Entry>;
    Storage entries;
    bool needs_sort = false;

    struct Iterator {
        Storage::const_iterator it;
        using Pair = std::pair<int, const Integer&>;
        Pair operator*() const { return {it->vertex, *it->weight}; }
        struct Proxy { Pair value; const Pair* operator->() const { return &value; } };
        Proxy operator->() const { return {**this}; }
        bool operator!=(const Iterator& other) const { return it != other.it; }
        Iterator& operator++() { ++it; return *this; }
    };
    Iterator begin() const { return {entries.begin()}; }
    Iterator end() const { return {entries.end()}; }
    bool empty() const { return entries.empty(); }
    std::size_t size() const { return entries.size(); }
    Iterator upper_bound(int vertex) const {
        return {std::upper_bound(entries.begin(), entries.end(), vertex,
                [](int v, const Entry& edge) { return v < edge.vertex; })};
    }
    void append(int vertex, const Integer* weight) {
        if (!entries.empty() && entries.back().vertex >= vertex) needs_sort = true;
        entries.push_back({vertex, weight});
    }
    void seal(WeightPool& pool) {
        if (!needs_sort) return;
        std::sort(entries.begin(), entries.end(), [](const Entry& a, const Entry& b) {
            return a.vertex < b.vertex;
        });
        std::size_t write = 0;
        for (std::size_t i = 0; i < entries.size();) {
            const Entry entry = entries[i++];
            if (i == entries.size() || entries[i].vertex != entry.vertex) {
                entries[write++] = entry;
                continue;
            }
            Integer sum = *entry.weight;
            while (i < entries.size() && entries[i].vertex == entry.vertex)
                sum += *entries[i++].weight;
            pool.sums.push_back(std::move(sum));
            entries[write++] = {entry.vertex, &pool.sums.back()};
        }
        entries.resize(write);
        needs_sort = false;
    }
};

struct Network {
    std::shared_ptr<WeightPool> weights;
    std::vector<Neighbours> adjacency;
    std::vector<Integer> volume;
    explicit Network(int n)
        : weights(std::make_shared<WeightPool>()), adjacency(n), volume(n) {}
};

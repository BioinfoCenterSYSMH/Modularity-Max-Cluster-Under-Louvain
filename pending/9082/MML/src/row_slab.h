#ifndef MML_ROW_SLAB_H
#define MML_ROW_SLAB_H
// A new fork has no cached neighbor sums. Keep only a slot pointer per node
// until a row is actually populated. The 64-entry slabs own their storage,
// so a pointer stays valid across insertions. No branch borrows mutable rows.
template<class Row> class MMLRowSlab {
#ifdef MML_REFERENCE_DENSE_ROWS
    std::vector<Row> rows;
public:
    explicit MMLRowSlab(std::size_t n):rows(n) {}
    std::size_t size() const {return rows.size();}
    Row* find(std::size_t i) {return &rows[i];}
    const Row* find(std::size_t i) const {return &rows[i];}
    Row& operator[](std::size_t i) {return rows[i];}
    template<class F> void each(F f) {for(auto& r:rows) f(r);}
    template<class Bytes> void charge(Bytes& bytes) const {bytes.array(rows);}
#else
    static constexpr std::size_t width=64;
    std::vector<Row*> ptr;
    std::vector<std::unique_ptr<Row[]>> pages;
    std::size_t inserted=0;
public:
    explicit MMLRowSlab(std::size_t n):ptr(n,nullptr) {}
    std::size_t size() const {return ptr.size();}
    Row* find(std::size_t i) {return ptr[i];}
    const Row* find(std::size_t i) const {return ptr[i];}
    Row& operator[](std::size_t i) {
        if(ptr[i]) return *ptr[i];
        const auto off=inserted%width;
        if(!off) pages.emplace_back(std::make_unique<Row[]>(std::min(width,ptr.size()-inserted)));
        auto* row=&pages.back()[off]; ptr[i]=row; ++inserted; return *row;
    }
    template<class F> void each(F f) { for(auto* p:ptr) if(p) f(*p); }
    template<class Bytes> void charge(Bytes& bytes) const {
        // Charge even unallocated rows at the shared-state admission point.
        bytes.array(ptr);
        bytes.allocation(ptr.size(),sizeof(Row));
        const auto blocks=ptr.size()/width+(ptr.size()%width != 0);
        bytes.allocation(blocks,2*sizeof(std::unique_ptr<Row[]>)+64);
    }
#endif
};
#endif

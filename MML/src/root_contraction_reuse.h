#ifndef MML_ROOT_CONTRACTION_REUSE_H
#define MML_ROOT_CONTRACTION_REUSE_H

// Exact root contraction reuse. The graph owns the table. Records are shared
// read-only, and each lookup returns an independent new BranchLevel.
template<class W> struct BranchLevel;
namespace root_contraction {
struct Bucket {int source,unit,first,end;};
struct Order {
    std::vector<Bucket> tied;
    Labels single;
    explicit Order(int n):single(n,-1){}
    template<class Row>
    void note(int source,const Row& row,const Labels& first_unit,int same_unit=-1) {
        for(int i=0,size=static_cast<int>(row.size());i<size;) {
            const int u=same_unit<0?first_unit[row[i].first]:same_unit;
            int j=i+1;
            while(j<size && (same_unit>=0 || first_unit[row[j].first]==u))++j;
            if(j-i>=2)tied.push_back({source,u,i,j});
            i=j;
        }
    }
};
// Covers cache-held vectors, coarse adjacency and a conservative allocator
// allowance. All roots and workers in this process share this optional cap.
inline std::atomic<std::size_t>& bytes(){static std::atomic<std::size_t> value{0};return value;}
struct Charge {
    std::size_t held=0;
    bool take(std::size_t size) {
        constexpr std::size_t cap=16*1024*1024;
        auto n=bytes().load(std::memory_order_relaxed);
        do {if(size>cap-n)return false;} while(!bytes().compare_exchange_weak(n,n+size,std::memory_order_relaxed));
        held=size;return true;
    }
    ~Charge(){if(held)bytes().fetch_sub(held,std::memory_order_relaxed);}
    Charge()=default;Charge(const Charge&)=delete;
};
template<class W> struct Entry {
    Charge charge;
    std::shared_ptr<const BranchLevel<W>> coarse;
    std::unique_ptr<const Order> order;
    Labels group;
    std::uint64_t fingerprint=0;
};
template<class W> struct Table {
    using E=Entry<W>;
    static constexpr int slots=8, max_groups=128;
    std::mutex lock;
    std::array<std::shared_ptr<const E>,slots> entries{};
    int cursor=0;
    static bool eligible(std::size_t n,int count){return count<=max_groups && count>1 && std::size_t(count)*16<=n;}
    static std::uint64_t hash(const Labels& group){
        // Collisions cost one exact label-vector comparison. The sample is not a key.
        std::uint64_t h=group.size();
        for(std::size_t i=0;i<64;++i)h=(h ^ std::uint64_t(group[(i*(group.size()-1))/63]))*UINT64_C(1099511628211);
        return h;
    }
    std::shared_ptr<const E> get(const Labels& group,std::uint64_t h){
        std::lock_guard<std::mutex> guard(lock);
        for(auto& p:entries)if(p && p->fingerprint==h && p->group==group)return p;
        return {};
    }
    void put(const Labels& group,std::uint64_t h,const std::shared_ptr<BranchLevel<W>>& level,
             std::unique_ptr<Order> layout){
        auto p=std::make_shared<E>();
        AncestorBytes a(sizeof(E)+sizeof(Order)+256);
        a.array(group);a.array(layout->single);a.array(layout->tied);
        const auto need=level->ancestor_charge.bytes;
        if(need>16u*1024u*1024u || a.value()>16u*1024u*1024u-need || !p->charge.take(need+a.value()))return;
        p->fingerprint=h;p->group=group;p->coarse=level;p->order=std::move(layout);
        std::lock_guard<std::mutex> guard(lock);
        for(auto& item:entries)if(item && item->fingerprint==h && item->group==group)return;
        entries[cursor]=std::move(p);cursor=(cursor+1)%slots;
    }
};
}
#endif

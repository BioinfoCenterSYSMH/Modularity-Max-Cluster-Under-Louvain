#ifndef MML_ALLOCATION_GUARD_H
#define MML_ALLOCATION_GUARD_H
#include <atomic>
#include <cmath>
#include <stdexcept>
#include <cstdint>
// All descendants of a scan share one counter. Counts retained columns,
// including temporary unfiltered/duplicate outputs of different lanes.
namespace mml_budget {
struct Full : std::runtime_error {
    Full():std::runtime_error("MML_TILE_LIMIT: retained results exceed this interval's planning allowance."){}
};
struct Pressure : std::runtime_error {
    Pressure():std::runtime_error("MML_MEMORY_PRESSURE: working memory approached the requested or detected limit."){}
};
struct Meter {
    double bytes, ceiling;
    std::atomic<std::uint64_t> charged{0}, probes{0};
    Meter(double mb, double rss) : bytes(mb*1048576.0), ceiling(rss) {
        if (!(mb>0 && rss>0)) throw std::invalid_argument("Invalid MML memory budget.");
    }
};
inline thread_local Meter* active=nullptr;
struct Scope {
    Meter *previous;
    explicit Scope(Meter *p):previous(active){active=p;}
    ~Scope(){active=previous;}
};
void inspect(Meter&);
inline void retained(std::size_t n) {
    if (!active) return;
    std::uint64_t size=sizeof(int)*std::uint64_t(n)+320u;
    if (active->charged.fetch_add(size,std::memory_order_relaxed)+size>active->bytes) throw Full();
    if ((active->probes.fetch_add(1,std::memory_order_relaxed)&127u)==0) inspect(*active);
}
inline void poll(){
    if(!active)return;
    static thread_local std::uint32_t ticks=0;
    if (!(++ticks & 2047u)) inspect(*active);
}
}
#endif

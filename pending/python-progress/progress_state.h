#pragma once
#include <atomic>
#include <cstdint>
#include <mutex>
namespace mml_progress {
struct State {
    std::atomic<bool> cancel{false};
    // enabled is set on the caller before dispatch and never changed in-flight.
    bool enabled=false;
    std::mutex guard;
    int stage=0;
    std::uint64_t roots=0, done=0;
    std::atomic<std::uint64_t> local_leaves{0};
};
inline thread_local State* current=nullptr;
struct Scope {
    State* old;
    explicit Scope(State* s):old(current){current=s;}
    ~Scope(){current=old;}
};
inline void stage(int phase) {
    if (!current) return;
    std::lock_guard<std::mutex> g(current->guard); current->stage=phase;
}
inline void begin(std::size_t count){
    if (!current) return;
    std::lock_guard<std::mutex> g(current->guard);current->roots=count;current->stage=3;
}
inline void root_closed(){
    if (!current) return;
    std::lock_guard<std::mutex> g(current->guard);++current->done;
}
inline void leaf(){
    if(current) current->local_leaves.fetch_add(1,std::memory_order_relaxed);
}
}

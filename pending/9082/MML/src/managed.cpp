#include "allocation_guard.h"
#include "memory_os.h"
#include <chrono>
void mml_budget::inspect(Meter& meter) {
    using Clock = std::chrono::steady_clock;
    static thread_local auto previous=Clock::time_point::min();
    auto now=Clock::now();
    if(previous!=Clock::time_point::min() && now-previous<std::chrono::milliseconds(80)) return;
    previous=now;
    auto sample=mml_resource::sample();
    if(sample.rss/mml_resource::mib>meter.ceiling || sample.remaining()<4*mml_resource::mib)
        throw Pressure();
}
// [[Rcpp::export(rng = false)]]
Rcpp::List memory_os_cpp(){return memory_os_read();}

#pragma once
// Compile with MML_DIFF_PROFILE for the isolated measurement build only.
#ifdef MML_DIFF_PROFILE
namespace diff_meter {
struct Record { unsigned long long pivot_ns=0,pivot_edges=0,blocks=0,block_nodes=0,quick_ns=0,quick=0,row_ns=0,corrected_rows=0,fail=0,verified_rows=0,shared_moves=0,apply_ns=0,collect_calls=0,cold_edges=0,notify_edges=0,collect_ns=0,notify_ns=0,material_ns=0,attempts=0,elapsed_ns=0; };
inline thread_local Record v;
struct Clock {unsigned long long& slot;std::chrono::steady_clock::time_point t=std::chrono::steady_clock::now();~Clock(){slot+=std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now()-t).count();}};
inline thread_local int depth=0;
struct Flush {std::chrono::steady_clock::time_point t=std::chrono::steady_clock::now();Flush(){++depth;}~Flush(){if(--depth)return;auto p=std::getenv("MML_DIFF_LOG");if(!p)return;v.elapsed_ns=std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now()-t).count();static std::mutex m;std::lock_guard<std::mutex> g(m);std::ofstream f(p,std::ios::app);
#define DFIELD(k) f<<#k<<"="<<v.k<<" ";
DFIELD(pivot_ns) DFIELD(pivot_edges) DFIELD(blocks) DFIELD(block_nodes) DFIELD(quick_ns) DFIELD(quick) DFIELD(row_ns) DFIELD(corrected_rows) DFIELD(fail) DFIELD(verified_rows) DFIELD(shared_moves) DFIELD(apply_ns) DFIELD(collect_calls) DFIELD(cold_edges) DFIELD(notify_edges) DFIELD(collect_ns) DFIELD(notify_ns) DFIELD(material_ns) DFIELD(attempts) DFIELD(elapsed_ns)
#undef DFIELD
f<<"\n";v={};}};
}
#define DIFF_COUNT(k,x) (diff_meter::v.k+=(x))
#define DIFF_TIME(k) diff_meter::Clock differential_timer_##k{diff_meter::v.k}
#else
#define DIFF_COUNT(k,x) ((void)0)
#define DIFF_TIME(k) ((void)0)
#endif

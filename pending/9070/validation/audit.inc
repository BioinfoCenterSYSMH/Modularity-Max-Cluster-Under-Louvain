#include <chrono>
#ifdef _WIN32
#include <windows.h>
static unsigned long long auclock(){ULONG64 x=0;QueryThreadCycleTime(GetCurrentThread(),&x);return x;}
#else
#include <time.h>
static unsigned long long auclock(){timespec t;clock_gettime(CLOCK_THREAD_CPUTIME_ID,&t);return t.tv_sec*1000000000ull+t.tv_nsec;}
#endif
struct AUD {std::vector<int>a,rounds,levels;std::vector<double> cost;};
static thread_local AUD* ob70=nullptr;

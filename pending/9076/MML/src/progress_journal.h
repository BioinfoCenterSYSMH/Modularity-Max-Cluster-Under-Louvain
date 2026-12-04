#ifndef MML_PROGRESS_JOURNAL_H
#define MML_PROGRESS_JOURNAL_H
// One synchronous R caller, its joined worker pool, one exclusive journal.
namespace journal {
using Tick=std::chrono::steady_clock;
inline std::mutex lock;inline std::ofstream out;inline bool on=false;
inline thread_local int root=0,unit=0;
inline thread_local std::string buf;inline thread_local unsigned rows=0;
inline thread_local auto last=Tick::now();
inline std::atomic<unsigned long long> ticket{0};
inline long long cpu(){
#ifdef _WIN32
 FILETIME c,e,k,u;if(GetThreadTimes(GetCurrentThread(),&c,&e,&k,&u)){
  ULARGE_INTEGER a,b;a.LowPart=k.dwLowDateTime;a.HighPart=k.dwHighDateTime;
  b.LowPart=u.dwLowDateTime;b.HighPart=u.dwHighDateTime;return (a.QuadPart+b.QuadPart)*100;}
#elif defined(CLOCK_THREAD_CPUTIME_ID)
 struct timespec ts;if(!clock_gettime(CLOCK_THREAD_CPUTIME_ID,&ts))return ts.tv_sec*1000000000LL+ts.tv_nsec;
#endif
 return -1;
}
inline thread_local long long previous=-1;
inline void charge(){long long t=cpu(); if(root&&t>=0&&previous>=0&&t>previous){
 buf+="rootcpu\t"+std::to_string(root)+"\t0\t-\t-\t1\t0\t"+std::to_string(t-previous)+"\t0\n";} previous=t;}
inline long long ms(){return std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now().time_since_epoch()).count();}
inline void flush(){if(!on||buf.empty())return;charge();std::lock_guard<std::mutex> g(lock);
 out<<"@\t"<<ms()<<"\n"<<buf;out.flush(); buf.clear();rows=0;last=Tick::now();}
inline void event(const std::string& kind,const std::string& lo="-",const std::string& hi="-",bool lc=true,bool rc=false,long long extra=0){
 if(!on)return;
 buf+=kind+"\t"+std::to_string(root)+"\t"+std::to_string(unit)+"\t"+lo+"\t"+hi+"\t"+(lc?"1":"0")+"\t"+(rc?"1":"0")+"\t"+std::to_string(extra)+"\t"+std::to_string(std::hash<std::thread::id>{}(std::this_thread::get_id()))+"\n";
 if(++rows>=128||Tick::now()-last>std::chrono::seconds(1))flush();
}
struct Session{Session(){const char* p=std::getenv("MML_COVERAGE_FILE");if(!p||!*p)return;
 out.clear();out.open(p,std::ios::app);on=bool(out);if(on){event("native");flush();}}
 ~Session(){if(on){flush();out.close();on=false;}}};
struct Loc{int r,c;Loc(int a,int b):r(root),c(unit){if(on)charge();root=a;unit=b;}~Loc(){if(on){charge();flush();}root=r;unit=c;}};
}
#endif

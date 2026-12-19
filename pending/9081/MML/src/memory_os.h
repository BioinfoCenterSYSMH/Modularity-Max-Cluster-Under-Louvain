#ifndef MML_MEMORY_OS_H
#define MML_MEMORY_OS_H

// Measure additional capacity for this process. A snapshot reserves no memory.
#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <limits>
#include <sstream>
#include <string>
#include <thread>
#if defined(_WIN32)
#ifndef NOMINMAX
#define NOMINMAX
#endif
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#include <windows.h>
#ifndef PSAPI_VERSION
#define PSAPI_VERSION 2
#endif
#include <psapi.h>
#elif defined(__linux__) || defined(__APPLE__)
#include <sys/resource.h>
#include <unistd.h>
#if defined(__APPLE__)
#include <mach/mach.h>
#endif
#endif

namespace mml_resource {
constexpr double mib = 1048576.;
constexpr double unknown = std::numeric_limits<double>::infinity();
inline double free_part(double cap, double used) {
    return std::max(0., cap - used);
}

struct Sample {
    double rss = 0, peak = 0, virtual_size = 0;
    double phys = unknown, commit = unknown, address = unknown;
    double job = unknown, process = unknown, group = unknown, group_limit = unknown;
    double quota = unknown;
    unsigned cores = std::max(1u, std::thread::hardware_concurrency());
    bool group_detected = false, job_peak_used = false;
    void limit_cpu(double value) {
        if (value > 0) {
            quota = std::min(quota,value);
            if (value < cores) cores = std::max(1u,static_cast<unsigned>(value));
        }
    }
    double remaining() const {
        return std::min({phys,commit,address,job,process,group});
    }
};

#if defined(__linux__)
inline std::string unescape(const std::string& s) {
    std::string result;
    for (std::size_t j=0; j<s.size(); ++j) {
        if (s[j]=='\\' && j+3<s.size() && s.find_first_not_of("01234567",j+1)>j+3) {
            result += char(64*(s[j+1]-'0')+8*(s[j+2]-'0')+(s[j+3]-'0'));
            j+=3;
        } else result += s[j];
    }
    return result;
}
inline double read_nonnegative(const std::string& path) {
    double val = 0;
    std::ifstream file(path);
    return file >> val && std::isfinite(val) && val>=0 ? val : unknown;
}
inline bool controller(const std::string& list, const std::string& item) {
    return ("," + list + ",").find("," + item + ",") != std::string::npos;
}
inline void groups(Sample& s) {
    std::string line, v2, v1_mem, v1_cpu;
    std::ifstream membership("/proc/self/cgroup");
    while (std::getline(membership,line)) {
        const auto first = line.find(':');
        if (first==std::string::npos) continue;
        const auto second = line.find(':',first+1);
        if (second==std::string::npos) continue;
        std::string name=line.substr(first+1,second-first-1), path=line.substr(second+1);
        if (name.empty()) v2=path;
        if (controller(name,"memory")) v1_mem=path;
        if (controller(name,"cpu")) v1_cpu=path;
    }
    std::ifstream mounts("/proc/self/mountinfo");
    while (std::getline(mounts,line)) {
        auto dash=line.find(" - cgroup");
        if (dash==std::string::npos) continue;
        std::string ignore,root,mount,type,controllers;
        std::istringstream lhs(line.substr(0,dash)), rhs(line.substr(dash+3));
        if (!(lhs>>ignore>>ignore>>ignore>>root>>mount) || !(rhs>>type>>ignore>>controllers)) continue;
        const bool unified=type=="cgroup2";
        const bool mem=unified || (type=="cgroup" && controller(controllers,"memory"));
        const bool cpu=unified || (type=="cgroup" && controller(controllers,"cpu"));
        if (!mem && !cpu) continue;
        const std::string path=unified ? v2 : mem ? v1_mem : v1_cpu;
        if (path.empty() || path[0]!='/') continue;
        mount=unescape(mount);
        root=unescape(root);
        if (mount.empty() || mount[0]!='/') continue;
        std::string suffix = path;
        if (path==root || path.find("/../")!=std::string::npos ||
            (path.size()>=3 && path.compare(path.size()-3,3,"/..")==0)) suffix.clear();
        else if (root!="/" && !path.compare(0,root.size()+1,root+"/")) suffix=path.substr(root.size());
        if (suffix=="/") suffix.clear();
        std::string here=mount+suffix;
        while (true) {
            if (mem) {
                s.group_detected=true;
                const double cap=read_nonnegative(here+(unified ? "/memory.max" : "/memory.limit_in_bytes"));
                // v1 advertises LONG_MAX rounded to a page boundary when unlimited.
                if (cap < static_cast<double>(1ULL<<60)) {
                    const double usage=read_nonnegative(here+(unified ? "/memory.current" : "/memory.usage_in_bytes"));
                    s.group_limit=std::min(s.group_limit,cap);
                    s.group=std::min(s.group,free_part(cap,usage));
                }
            }
            if (cpu) {
                if (unified) {
                    double q,p;
                    std::ifstream rate(here+"/cpu.max");
                    if (rate>>q>>p && p>0) s.limit_cpu(q/p);
                } else {
                    double q=read_nonnegative(here+"/cpu.cfs_quota_us");
                    double p=read_nonnegative(here+"/cpu.cfs_period_us");
                    if (p>0 && std::isfinite(q)) s.limit_cpu(q/p);
                }
            }
            if (here.size()<=mount.size()) break;
            auto slash=here.rfind('/');
            if (slash==std::string::npos || slash<mount.size()) break;
            here.resize(slash);
        }
    }
}

inline void linux_sample(Sample& s) {
    std::string line;
    std::ifstream mem("/proc/meminfo");
    while (std::getline(mem,line)) {
        double x;
        if (!line.compare(0,8,"MemFree:") && std::istringstream(line.substr(8))>>x) s.phys=x*1024.;
        if (!line.compare(0,13,"MemAvailable:") && std::istringstream(line.substr(13))>>x) {
            s.phys=x*1024.; break;
        }
    }
    std::ifstream status("/proc/self/status");
    while (std::getline(status,line)) {
        double x;
        if (!line.compare(0,6,"VmRSS:") && std::istringstream(line.substr(6))>>x) s.rss=x*1024.;
        if (!line.compare(0,6,"VmHWM:") && std::istringstream(line.substr(6))>>x) s.peak=x*1024.;
        if (!line.compare(0,7,"VmSize:") && std::istringstream(line.substr(7))>>x) s.virtual_size=x*1024.;
        if (!line.compare(0,18,"Cpus_allowed_list:")) {
            // The kernel reports effective cpuset and process affinity together.
            std::istringstream ranges(line.substr(18)); unsigned n=0,lo,hi;
            while (ranges>>lo) {
                hi=lo;
                if (ranges.peek()=='-') {ranges.get();if (!(ranges>>hi) || hi<lo) break;}
                n+=hi-lo+1;
                if (ranges.get()!=',') break;
            }
            if (n) s.cores=std::min(n,s.cores);
        }
    }
    groups(s);
}
#endif

inline Sample sample() {
    Sample s;
#if defined(_WIN32)
    MEMORYSTATUSEX status{};
    status.dwLength=sizeof(status);
    if (GlobalMemoryStatusEx(&status)) {
        s.phys=static_cast<double>(status.ullAvailPhys);
        s.commit=static_cast<double>(status.ullAvailPageFile);
        s.address=static_cast<double>(status.ullAvailVirtual);
    }
    auto proc=GetCurrentProcess();
    PROCESS_MEMORY_COUNTERS_EX info{};
    bool ok=GetProcessMemoryInfo(proc,reinterpret_cast<PROCESS_MEMORY_COUNTERS*>(&info),sizeof(info))!=0;
    if (ok) { s.rss=info.WorkingSetSize; s.peak=info.PeakWorkingSetSize; }
    DWORD_PTR mask=0,full=0;
    const unsigned logical=s.cores;
    if (GetProcessAffinityMask(proc,&mask,&full) && mask) {
        unsigned n=0; for (;mask;mask&=mask-1) ++n;
        s.cores=std::min(s.cores,n);
    }
    BOOL active=FALSE;
    if (IsProcessInJob(proc,nullptr,&active) && active) {
        JOBOBJECT_EXTENDED_LIMIT_INFORMATION job{};
        if (QueryInformationJobObject(nullptr,JobObjectExtendedLimitInformation,&job,sizeof(job),nullptr)) {
            DWORD flags=job.BasicLimitInformation.LimitFlags;
            if (flags & JOB_OBJECT_LIMIT_PROCESS_MEMORY)
                s.process=ok ? free_part(job.ProcessMemoryLimit,info.PrivateUsage) : 0;
            if (flags & JOB_OBJECT_LIMIT_JOB_MEMORY) {
                // JobObjectMemoryUsageInformation is class 28. Some MinGW
                // headers still call it JobObjectReserved11Information.
                ULONGLONG usage[2]={0,0};
                const bool live=QueryInformationJobObject(nullptr,static_cast<JOBOBJECTINFOCLASS>(28),
                    usage,sizeof(usage),nullptr)!=0 && usage[0]<=usage[1];
                s.job=free_part(job.JobMemoryLimit,live ? usage[0] : job.PeakJobMemoryUsed);
                s.job_peak_used=!live;
            }
        }
        DWORD rate[2]={0,0};
        if (QueryInformationJobObject(nullptr,JobObjectCpuRateControlInformation,rate,sizeof(rate),nullptr)
            && (rate[0]&JOB_OBJECT_CPU_RATE_CONTROL_ENABLE)) {
            unsigned q=(rate[0]&JOB_OBJECT_CPU_RATE_CONTROL_MIN_MAX_RATE) ? rate[1]>>16 :
                       (rate[0]&JOB_OBJECT_CPU_RATE_CONTROL_HARD_CAP) ? rate[1] : 0;
            if (q>0 && q<=10000) s.limit_cpu(logical*q/10000.);
        }
    }
#elif defined(__linux__)
    linux_sample(s);
#elif defined(__APPLE__)
    mach_task_basic_info_data_t info{};
    mach_msg_type_number_t count=MACH_TASK_BASIC_INFO_COUNT;
    if (task_info(mach_task_self(),MACH_TASK_BASIC_INFO,reinterpret_cast<task_info_t>(&info),&count)==KERN_SUCCESS) {
        s.rss=info.resident_size; s.peak=info.resident_size_max; s.virtual_size=info.virtual_size;
    }
    auto host=mach_host_self();
    vm_statistics64_data_t vm{};
    count=HOST_VM_INFO64_COUNT;
    if (host_statistics64(host,HOST_VM_INFO64,reinterpret_cast<host_info64_t>(&vm),&count)==KERN_SUCCESS)
        s.phys=(double(vm.free_count)+vm.inactive_count)*vm_kernel_page_size;
    mach_port_deallocate(mach_task_self(),host);
#endif
#if (defined(__linux__) || defined(__APPLE__)) && defined(RLIMIT_AS)
    struct rlimit lim{};
    if (getrlimit(RLIMIT_AS,&lim)==0 && lim.rlim_cur!=RLIM_INFINITY)
        s.address=s.virtual_size>0 ? free_part(double(lim.rlim_cur),s.virtual_size) : 0;
#endif
    return s;
}
} // namespace mml_resource

inline Rcpp::List memory_os_read() {
    using namespace mml_resource;
    const auto s=sample();
    return Rcpp::List::create(
        Rcpp::_["rss_mb"]=s.rss/mib, Rcpp::_["peak_mb"]=std::max(s.rss,s.peak)/mib,
        Rcpp::_["available_mb"]=s.remaining()/mib, Rcpp::_["cores"]=static_cast<int>(s.cores),
        Rcpp::_["rss_known"]=s.rss>0, Rcpp::_["physical_free_mb"]=s.phys/mib,
        Rcpp::_["commit_free_mb"]=s.commit/mib,Rcpp::_["address_free_mb"]=s.address/mib,
        Rcpp::_["job_free_mb"]=s.job/mib,Rcpp::_["job_peak_used"]=s.job_peak_used,
        Rcpp::_["process_free_mb"]=s.process/mib,Rcpp::_["cgroup_free_mb"]=s.group/mib,
        Rcpp::_["cgroup_limit_mb"]=s.group_limit/mib,Rcpp::_["cgroup_detected"]=s.group_detected,
        Rcpp::_["quota_cores"]=s.quota);
}
#endif

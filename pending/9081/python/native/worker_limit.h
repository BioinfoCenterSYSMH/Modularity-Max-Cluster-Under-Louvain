#pragma once
#include <cstdint>
#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX 1
#endif
#include <windows.h>
#elif defined(__linux__)
#include <sys/resource.h>
#endif

// Private process only. Never lower the limit on the caller or its parent.
// Some Windows job policies disallow nesting. Report this case and let the
// supervisor enforce a sampled RSS stop rather than claiming a hard limit.
inline const char* set_worker_limit(std::uint64_t bytes) {
    if(!bytes)return "sampled";
#ifdef _WIN32
    HANDLE job=CreateJobObjectW(nullptr,nullptr);
    if(job) {
        JOBOBJECT_EXTENDED_LIMIT_INFORMATION info{};
        info.BasicLimitInformation.LimitFlags=JOB_OBJECT_LIMIT_PROCESS_MEMORY;
        info.ProcessMemoryLimit=static_cast<SIZE_T>(bytes);
        if(SetInformationJobObject(job,JobObjectExtendedLimitInformation,&info,sizeof(info))
           && AssignProcessToJobObject(job,GetCurrentProcess()))
            return "windows_process_commit"; // OS closes the handle on process exit
        CloseHandle(job);
    }
#elif defined(__linux__)
    struct rlimit lim{};
    if(getrlimit(RLIMIT_AS,&lim)==0){
        if(lim.rlim_cur==RLIM_INFINITY || bytes<lim.rlim_cur) lim.rlim_cur=bytes;
        if(setrlimit(RLIMIT_AS,&lim)==0)return "linux_address_space";
    }
#endif
    return "sampled";
}

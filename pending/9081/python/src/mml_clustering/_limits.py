"""Read-only MML resource check for a new local child process.

available_bytes is the minimum of observed physical, shared and child ceilings
in bytes, BEFORE any safety margin. Compare it with the whole extra footprint
(including child startup). It is neither a reservation nor a prediction.
An existing process must check its own virtual-address headroom separately.
"""
from __future__ import annotations

import json
import os
import re
import sys
from pathlib import Path, PurePosixPath

import psutil


def _read(path):
    try:
        return Path(path).read_text(encoding="utf-8", errors="replace").strip()
    except OSError:
        return None


def _integer(value):
    try:
        return int(value)
    except (TypeError, ValueError):
        return None


def _unescape(value):
    return re.sub(r"\\([0-7]{3})", lambda m: chr(int(m[1], 8)), value)


def _linux_groups(read=_read):
    """Resolve actual mount roots, including cgroup namespaces and v1 hybrids."""
    membership = {}
    for line in (read("/proc/self/cgroup") or "").splitlines():
        fields = line.split(":", 2)
        if len(fields) == 3:
            for key in fields[1].split(","):
                membership[key] = PurePosixPath(fields[2])
    seen = set()
    for line in (read("/proc/self/mountinfo") or "").splitlines():
        left, _, right = line.partition(" - ")
        a, b = left.split(), right.split()
        if len(a) < 5 or len(b) < 3 or b[0] not in ("cgroup", "cgroup2"):
            continue
        root, mount = map(lambda s: PurePosixPath(_unescape(s)), a[3:5])
        if not mount.is_absolute():
            continue
        v2 = b[0] == "cgroup2"
        controls = {""} if v2 else {"memory", "cpu", "cpuset"} & set(b[2].split(","))
        for key in sorted(controls & membership.keys()):
            cg = membership[key]
            # In a private namespace /proc can be relative to the namespace
            # root while mountinfo still shows the host's root.
            rel = cg.relative_to(root) if cg.is_relative_to(root) else cg.relative_to("/")
            if ".." in rel.parts:
                rel = PurePosixPath(".")
            here = mount / rel
            while True:
                marker = (key, here)
                if marker not in seen:
                    seen.add(marker)
                    get = lambda name: read(str(here / name))
                    row = {"path": str(here), "version": 2 if v2 else 1}
                    if v2 or key == "memory":
                        limit = get("memory.max" if v2 else "memory.limit_in_bytes")
                        used = _integer(get("memory.current" if v2 else "memory.usage_in_bytes"))
                        if limit is not None:
                            value = _integer(limit)
                            # v1 with no limit commonly exposes LONG_MAX rounded down.
                            finite = value is not None and 0 <= value < (1 << 60)
                            row["limit_bytes"] = value if finite else None
                            row["used_bytes"] = used
                            if finite and used is not None and used >= 0:
                                row["headroom_bytes"] = max(0, value - used)
                            elif finite:
                                row["usage_unknown"] = True
                        if v2:
                            high = _integer(get("memory.high"))
                            if high is not None:
                                row["throttle_bytes"] = high
                    if v2 or key == "cpu":
                        vals = (get("cpu.max") or "").split() if v2 else [
                            get("cpu.cfs_quota_us"), get("cpu.cfs_period_us")]
                        if len(vals) == 2:
                            q, p = map(_integer, vals)
                            if q and p and q > 0 and p > 0:
                                row["quota_cores"] = q / p
                    if v2 or key == "cpuset":
                        cpus = get("cpuset.cpus.effective" if v2 else "cpuset.effective_cpus")
                        cpus = cpus or get("cpuset.cpus")
                        if cpus and re.fullmatch(r"\d+(-\d+)?(,\d+(-\d+)?)*", cpus):
                            counts = [list(map(int, item.split("-"))) for item in cpus.split(",")]
                            row["cpuset_count"] = sum(t[-1] - t[0] + 1 for t in counts)
                    if len(row) > 2:
                        yield row
                if here == mount:
                    break
                here = here.parent


def _windows():
    import ctypes as c
    from ctypes import wintypes as w
    dll = c.WinDLL("kernel32", use_last_error=True)
    class Memory(c.Structure):
        _fields_ = [("length", w.DWORD), ("load", w.DWORD)] + [
            (x, c.c_uint64) for x in ("phys", "available", "totalcommit", "availcommit",
                                      "virtual", "availvirtual", "ext")]
    class Basic(c.Structure):
        _fields_ = [("proc_time", c.c_int64), ("job_time", c.c_int64), ("flags", w.DWORD),
                    ("minws", c.c_size_t), ("maxws", c.c_size_t), ("procs", w.DWORD),
                    ("affinity", c.c_size_t), ("priority", w.DWORD), ("sched", w.DWORD)]
    class Extended(c.Structure):
        _fields_ = [("basic", Basic), ("io", c.c_uint64 * 6)] + [(x, c.c_size_t) for x in
                    ("proc_limit", "job_limit", "peak_proc", "peak_job")]
    def query(code, obj):
        return dll.QueryInformationJobObject(None, code, c.byref(obj), c.sizeof(obj), None)
    data = {}
    mem = Memory()
    mem.length = c.sizeof(mem)
    if dll.GlobalMemoryStatusEx(c.byref(mem)):
        data.update(physical_available_bytes=mem.available, commit_available_bytes=mem.availcommit)
    job = w.BOOL()
    dll.GetCurrentProcess.restype = w.HANDLE
    dll.IsProcessInJob.argtypes = [w.HANDLE, w.HANDLE, c.POINTER(w.BOOL)]
    if not dll.IsProcessInJob(dll.GetCurrentProcess(), None, c.byref(job)):
        data["job_query_failed"] = True
        return data
    data["in_job"] = bool(job.value)
    if not job.value:
        return data
    ext = Extended()
    if query(9, ext):  # JobObjectExtendedLimitInformation
        flags = ext.basic.flags
        if flags & 0x100:
            data["process_limit_bytes"] = ext.proc_limit
        if flags & 0x200:
            # Peak usage is conservative even where the current Job usage
            # query is unsupported. Never treat a per-process peak as group usage.
            data.update(job_limit_bytes=ext.job_limit, job_peak_bytes=ext.peak_job,
                        conservative_job_headroom_bytes=max(0, ext.job_limit - ext.peak_job))
    else:
        data["job_query_failed"] = True
    rate = (w.DWORD * 2)()
    if query(15, rate) and rate[0] & 1:  # JobObjectCpuRateControlInformation
        percent100 = rate[1] >> 16 if rate[0] & 16 else (rate[1] if rate[0] & 4 else 0)
        if 0 < percent100 <= 10000:
            data["quota_cores"] = percent100 * (psutil.cpu_count() or 1) / 10000
    return data


def _combine(src):
    bounds = {"physical": src["physical_available_bytes"]}
    cores = [src["affinity_count"]]
    for index, row in enumerate(src.get("cgroups", [])):
        if "headroom_bytes" in row:
            bounds["cgroup_" + str(index)] = row["headroom_bytes"]
        elif row.get("usage_unknown"):
            bounds["cgroup_unknown_" + str(index)] = 0
        for key in ("cpuset_count", "quota_cores"):
            if key in row:
                cores.append(row[key])
    win = src.get("windows", {})
    for key in ("physical_available_bytes", "commit_available_bytes",
                "process_limit_bytes", "conservative_job_headroom_bytes"):
        if key in win:
            bounds[key] = win[key]
    if "quota_cores" in win:
        cores.append(win["quota_cores"])
    # A fresh child inherits the absolute address limit, not the parent's VMS.
    if "rlimit_as_bytes" in src:
        bounds["new_child_address_space"] = src["rlimit_as_bytes"]
    src["bounds_bytes"] = bounds
    return dict(available_bytes=min(bounds.values()), logical_cpus=max(1, int(min(cores))),
                effective_cpu_capacity=min(cores), sources=src,
                interpretation="Additional footprint of a fresh child before reserve. "
                "Shared RAM, visible limits and usage can change. CPU quotas rounded down "
                "to whole workers, minimum one. No guarantee against OOM or hidden limits.")


def snapshot():
    proc = psutil.Process()
    vm = psutil.virtual_memory()
    try:
        affinity = len(proc.cpu_affinity())
    except (AttributeError, psutil.Error, OSError):
        affinity = len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else 0
    src = dict(platform=sys.platform, physical_total_bytes=vm.total,
               physical_available_bytes=vm.available, affinity_count=affinity or psutil.cpu_count() or 1)
    if sys.platform == "win32":
        src["windows"] = _windows()
    if sys.platform.startswith("linux"):
        src["cgroups"] = list(_linux_groups())
    if os.name == "posix":
        import resource
        if hasattr(resource, "RLIMIT_AS"):
            soft, _ = resource.getrlimit(resource.RLIMIT_AS)
            if soft != resource.RLIM_INFINITY and soft >= 0:
                src["rlimit_as_bytes"] = soft
                src["current_process_as_remaining_bytes"] = max(0, soft - proc.memory_info().vms)
    return _combine(src)


if __name__ == "__main__":
    print(json.dumps(snapshot(), indent=2, allow_nan=False))

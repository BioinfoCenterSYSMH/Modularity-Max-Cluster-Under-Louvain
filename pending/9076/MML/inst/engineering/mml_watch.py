"""Bounded Linux diagnostics for an MML Simple full-path run (Python 3.8+)."""
import argparse
import collections
import datetime
import json
import multiprocessing
import os
from pathlib import Path
import re
import signal
import struct
import sys
import time


PROC = Path("/proc")
GIB = 1024 ** 3
SLOT = struct.Struct("<128Q")  # Legacy MML1
SLOT_V2 = struct.Struct("<132Q")
SLOT_V3 = struct.Struct("<135Q")
SLOT_V4 = struct.Struct("<142Q")
SLOT_V5 = struct.Struct("<152Q")
SLOT_V6 = struct.Struct("<172Q")
SLOT_V7 = struct.Struct("<185Q")
SLOT_V9 = struct.Struct("<187Q")
SLOT_V10 = struct.Struct("<191Q")
NATIVE_FORMATS = {2*SLOT.size:(SLOT,0x4d4d4c31),2*SLOT_V2.size:(SLOT_V2,0x4d4d4c32),
                  2*SLOT_V3.size:(SLOT_V3,0x4d4d4c33),
                  2*SLOT_V4.size:(SLOT_V4,0x4d4d4c34),
                  2*SLOT_V5.size:(SLOT_V5,0x4d4d4c35),
                  2*SLOT_V6.size:(SLOT_V6,0x4d4d4c36),
                  2*SLOT_V7.size:(SLOT_V7,0x4d4d4c38),
                  2*SLOT_V9.size:(SLOT_V9,0x4d4d4c39), 2*SLOT_V10.size:(SLOT_V10,0x4d4d4c41)}
PHASE = ("none entry graph_build plan root_prepare move contraction scoring envelope "
         "legacy_replay pool_wait pool_control merge output root_cache_wait "
         "component_thresholds cap_bound initial_ranges prefix_sweep paired_move multi_move").split()
COUNT = dict(enumerate(("visits roots_started branches_received donations_accepted "
    "snapshot_budget_replays exact_endpoint_cpp endpoint_filter_decided endpoint_direct "
    "exact_filter_overlap exact_filter_unavailable exact_generic_graph ratio_word ratio_limbs "
    "ratio_cpp bins_limbs bins_other contractions scores envelopes arm128_nodes "
    "raw_wide_move_degrees native_u64_nodes arbitrary_nodes max_pending_siblings "
    "pending_siblings ready_jobs_last pool_waiters_last exact_width_samples "
    "sampled_proven_wide_products").split(), start=12))
COUNT.update(enumerate(("legacy_points failed_worker root_cache_builds root_cache_lookups "
    "legacy_comparisons legacy_width_samples legacy_proven_wide").split(), start=51))
COUNT[62]="worker_bad_alloc"
COUNT.update(enumerate(("prefix_sweep_entries prefix_sweep_leaves prefix_sweep_visits "
                        "recorded_leaves worker_new_partitions deep_forks deep_children "
                        "bucket_checked_rows bucket_rows bucket_offered bucket_retained "
                        "clean_direct_rows clean_direct_candidates clean_direct_zero_source clean_direct_splits").split(), start=112))
V2_COUNT = dict(enumerate(("pending_rows","pending_edits","pending_old_groups","pending_new_slots"), start=127))
V3_COUNT = dict(enumerate(("level_prechecks","level_certified","level_trivial"), start=131))
V4_COUNT = dict(enumerate(("tiny_attempts", "tiny_certified", "tiny_limit", "tiny_uncertain", "tiny_unbounded", "tiny_blocks", "tiny_units"), start=134))
V5_COUNT = dict(enumerate(('paired_attempts', 'paired_visits', 'paired_row_tests', 'paired_shared_rows', 'paired_merges', 'paired_fallbacks', 'paired_checkpoint_denied', 'paired_row_budget_denied', 'paired_pool_yields', 'paired_pool_shared_rows'), start=141))
V6_COUNT = dict(enumerate(('multi_attempts', 'multi_groups3', 'multi_groups4', 'multi_visits3', 'multi_visits4', 'multi_shared_rows3', 'multi_shared_rows4', 'multi_prefix_shared3', 'multi_prefix_shared4', 'multi_pool_shared3', 'multi_pool_shared4', 'multi_merges', 'multi_width_returns', 'multi_state_budget_denied', 'multi_row_budget_denied', 'multi_pool_yields', 'multi_prefix_batches', 'multi_shared_rows2', 'multi_visits2', 'multi_plan_optional_peak_bytes'), start=151))
V7_COUNT = dict(enumerate(("portable_trained","portable_stays","portable_cold_stays","portable_blocks","portable_skipped_nodes","successful_moves","scores_incremental","memo_builds","memo_hits","exact_sign","exact_fixed128","exact_fixed256","memo_skipped"), start=171))
V9_COUNT = dict(enumerate(("majority_trained","majority_survived_external"), start=184))
V10_COUNT=dict(enumerate(("ordered_mask_runs","ordered_mask_nodes","ordered_pair_nodes","ordered_multi_nodes"),start=186))
REASONS = {1:"endpoint_filter_overlap", 2:"endpoint_filter_unavailable", 3:"threshold_cpp",
           4:"wide_bin", 5:"arbitrary_graph_endpoint",6:"legacy_exact_comparison"}
WORKER_NAME = re.compile(r"mml-(\d+)-(\d+)-(main|w\d+)\.bin\Z")


def text(path):
    try:
        return path.read_text()
    except (OSError, UnicodeError):
        return ""


def now():
    return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")


def parse_cpus(spec):
    values = set()
    for part in spec.split(","):
        fields = part.strip().split("-")
        if len(fields) not in (1, 2):
            raise ValueError("Invalid CPU list")
        first, last = int(fields[0]), int(fields[-1])
        if first < 0 or last < first or last > 65535:
            raise ValueError("Invalid CPU number or range")
        values.update(range(first, last + 1))
    return sorted(values)


def read_stat(path):
    # comm can contain spaces and parentheses. The last ')' ends this field.
    raw = text(path)
    if not raw or ")" not in raw:
        return None
    f = raw[raw.rindex(")") + 2:].split()
    if len(f) < 37:
        return None
    return {"state":f[0], "ticks":int(f[11])+int(f[12]), "start":int(f[19]),
            "minor":int(f[7]), "major":int(f[9]), "cpu":int(f[36])}


def number(path):
    value = text(path).strip()
    return int(value) if value.isdigit() else None


def keyvals(path):
    fields = {}
    for row in text(path).splitlines():
        v = row.split()
        if len(v) == 2 and v[1].isdigit():
            fields[v[0]] = int(v[1])
    return fields


def memberships_for(path):
    result={}
    for line in text(path).splitlines():
        fields=line.split(":",2)
        if len(fields)!=3: continue
        if fields[:2]==["0",""]: result[2]=fields[2]
        if "memory" in fields[1].split(","): result[1]=fields[2]
    return result


def resolve_memory_dir(pid, override=None, proc=PROC):
    if override:
        directory = Path(override)
        if (directory/"memory.current").exists(): return directory, 2
        if (directory/"memory.usage_in_bytes").exists(): return directory, 1
        raise RuntimeError("Explicit memory-dir has no v1/v2 memory counters")
    memberships = memberships_for(proc/str(pid)/"cgroup")
    for row in text(proc/"self"/"mountinfo").splitlines():
        left, sep, right = row.partition(" - ")
        if not sep: continue
        a, b = left.split(), right.split()
        if len(a)<6 or len(b)<3: continue
        version = 2 if b[0]=="cgroup2" else 1 if b[0]=="cgroup" and "memory" in b[2].split(",") else 0
        if version not in memberships: continue
        unescape = lambda s: re.sub(r"\\([0-7]{3})", lambda m: chr(int(m[1],8)), s)
        root, mount, member = Path(unescape(a[3])), Path(unescape(a[4])), Path(memberships[version])
        try:
            relative = member.relative_to(root)
        except ValueError:
            # A private cgroup namespace can expose its own root as '/'.
            if member != Path("/") or memberships_for(proc/"self"/"cgroup").get(version) != str(member):
                continue
            relative = Path(".")
        if ".." in relative.parts: continue
        candidate = mount / relative
        if (candidate/("memory.current" if version==2 else "memory.usage_in_bytes")).is_file():
            return candidate, version
    return None, 0


def psi(path):
    out = {}
    for row in text(path).splitlines():
        parts = row.split()
        if not parts: continue
        for part in parts[1:]:
            if part.startswith("total=") and part[6:].isdigit():
                out[parts[0]] = int(part[6:])
    return out


def memory_snapshot(directory, version, proc=PROC):
    out = {"scope":"unavailable"}
    if directory is None: return out
    out["scope"] = "cgroup_v%d" % version
    names = ("memory.current","memory.peak","memory.max","memory.swap.current") if version==2 else (
        "memory.usage_in_bytes","memory.max_usage_in_bytes","memory.limit_in_bytes","memory.memsw.usage_in_bytes")
    for k,name in zip(("current","peak","limit","swap_or_memsw"),names):
        out[k] = number(directory/name)
    if out["limit"] is not None and out["limit"] >= 1 << 60: out["limit"] = None
    if version == 2:
        events = keyvals(directory/"memory.events")
        pressure = psi(directory/"memory.pressure")
        if pressure: out["pressure_scope"] = "target_cgroup"
    else:
        events = keyvals(directory/"memory.oom_control")
        failcnt = number(directory/"memory.failcnt")
        if failcnt is not None: events["failcnt"]=failcnt
        pressure = {}
    if not pressure:
        pressure = psi(proc/"pressure"/"memory")
        if pressure: out["pressure_scope"] = "host"
    out["events"],out["psi_total_us"] = events,pressure
    raw = keyvals(directory/"memory.stat")
    out["paging"] = {name:raw.get("total_"+name,raw.get(name)) for name in
                     ("pgmajfault","pgscan","pgsteal") if "total_"+name in raw or name in raw}
    return out


def core_ticks(cpus, proc=PROC):
    result = {}
    for row in text(proc/"stat").splitlines():
        f = row.split()
        if not f or not re.fullmatch("cpu[0-9]+",f[0]): continue
        cpu = int(f[0][3:])
        if cpu in cpus:
            ticks = [int(x) for x in f[1:9]]
            result[cpu] = (sum(ticks),sum(ticks[i] for i in (0,1,2,5,6) if i<len(ticks)))
    return result


def native_slot(data):
    layout = NATIVE_FORMATS.get(len(data))
    if layout is None: return None
    slot, magic = layout
    valid = []
    for offset in (0,slot.size):
        buf = data[offset:offset+slot.size]
        words = slot.unpack(buf)
        if words[0] and words[0] == words[-1] and words[1] == magic:
            valid.append((words[0],words,buf))
    if not valid: return None
    _, w, buf = max(valid, key=lambda t:t[0])
    phase = lambda code: PHASE[code] if code<len(PHASE) else "phase_"+str(code)
    short = lambda pos: buf[pos:pos+96].split(b"\0",1)[0].decode("ascii","replace")
    record = dict(tid=w[3],pid=w[2],worker=(w[4]-1 if w[4] else None),
                  phase=phase(w[5]),component=w[6]-1,root=w[7]-1,node=w[8]-1,nlevel=w[9],
                  updated_ms=w[10],lifecycle=w[11],r=[short(512),short(608)])
    record["counts"] = {name:w[i] for i,name in COUNT.items()}
    if slot in (SLOT_V2, SLOT_V3, SLOT_V4, SLOT_V5, SLOT_V6, SLOT_V7, SLOT_V9,SLOT_V10):
        record["format_version"] = {SLOT_V2:2, SLOT_V3:3, SLOT_V4:4, SLOT_V5:5, SLOT_V6:6, SLOT_V7:8, SLOT_V9:9,SLOT_V10:10}[slot]
        record["counts"].update({name:w[i] for i,name in V2_COUNT.items()})
    if slot in (SLOT_V3, SLOT_V4, SLOT_V5, SLOT_V6, SLOT_V7, SLOT_V9,SLOT_V10):
        record["counts"].update({name:w[i] for i,name in V3_COUNT.items()})
    if slot in (SLOT_V4, SLOT_V5, SLOT_V6, SLOT_V7, SLOT_V9,SLOT_V10):
        record["counts"].update({name:w[i] for i,name in V4_COUNT.items()})
    if slot in (SLOT_V5, SLOT_V6, SLOT_V7, SLOT_V9,SLOT_V10):
        record["counts"].update({name:w[i] for i,name in V5_COUNT.items()})
    if slot in (SLOT_V6,SLOT_V7,SLOT_V9,SLOT_V10):
        record["counts"].update({name:w[i] for i,name in V6_COUNT.items()})
    if slot in (SLOT_V7,SLOT_V9,SLOT_V10):
        record["counts"].update({name:w[i] for i,name in V7_COUNT.items()})
    if slot in (SLOT_V9,SLOT_V10):
        record["counts"].update({name:w[i] for i,name in V9_COUNT.items()})
    if slot is SLOT_V10:
        record["counts"].update({name:w[i] for i,name in V10_COUNT.items()})
    if w[41]:
        record["last_precision_event"] = dict(reason=REASONS.get(w[41],str(w[41])),bits=w[42],
            node=w[43]-1,phase=phase(w[44]),component=w[45]-1,root=w[46]-1,
            nlevel=w[47],time_ms=w[50],r=[short(704),short(800)])
    if w[52] or w[62] or (w[11] == 3 and w[58]):
        record["failure"]={"phase":phase(w[58]),"root":w[59]-1,"component":w[60]-1,
                           "node":w[61]-1,"bad_alloc":(w[62] if w[52] or w[62] else None),"nlevel":w[63]}
    record["max_sampled_bits"] = w[48]
    return record


def read_native(directory,pid):
    # The full-domain launch makes one native enumeration call. Select the most
    # recent call ID if a public wrapper also ran an earlier planning call.
    files = []
    for path in directory.glob("mml-%d-*.bin"%pid):
        m = WORKER_NAME.fullmatch(path.name)
        if m: files.append((int(m[2]),path))
    if not files: return {}
    call = max(t[0] for t in files)
    output = {}
    for call_id,path in files:
        if call_id != call: continue
        try:
            with path.open("rb") as f: rec = native_slot(f.read(max(NATIVE_FORMATS) + 1))
        except OSError: continue
        if rec and rec["pid"] == pid:
            rec["call"] = call
            output[str(rec["tid"])] = rec
    return output


def native_sampler(pipe, inherited, cpu, directory, pid):
    inherited.close()
    os.sched_setaffinity(0,{cpu})
    try:
        while pipe.recv():
            pipe.send(read_native(directory,pid))
    except (EOFError,BrokenPipeError,ConnectionResetError): pass
    finally: pipe.close()


def atomic_json(path, value):
    tmp = path.with_suffix(".tmp")
    with tmp.open("w",encoding="utf8") as f:
        json.dump(value,f,ensure_ascii=False,separators=(",",":"),allow_nan=False)
        f.write("\n")
    os.replace(tmp,path)


class Ring:
    def __init__(self,directory,limit):
        self.current=directory/"recent.ndjson"
        self.previous=directory/"previous.ndjson"
        self.limit=limit

    def write(self,record):
        data=(json.dumps(record,ensure_ascii=False,separators=(",",":"))+"\n").encode()
        if len(data)>self.limit: raise ValueError("One sample exceeds the ring capacity")
        if self.current.exists() and self.current.stat().st_size+len(data)>self.limit:
            os.replace(self.current,self.previous)
        with self.current.open("ab") as f: f.write(data)


def proc_tasks(pid,proc=PROC):
    root=proc/str(pid)/"task"
    tasks={}
    try: files=list(root.iterdir())
    except OSError: return tasks
    for path in files:
        if not path.name.isdigit(): continue
        stat=read_stat(path/"stat")
        if stat: tasks[int(path.name)] = stat
    return tasks


def task_activity(previous,current,dt,hz):
    result={}
    for tid,task in current.items():
        old=previous.get(tid)
        # A newly born or reused TID has no matched measurement interval yet.
        busy=None
        if old and old["start"]==task["start"] and dt:
            busy=round(max(0,task["ticks"]-old["ticks"])/(hz*dt),3)
        result[str(tid)]={"cpu_part":busy,"last_cpu":task["cpu"],"state":task["state"]}
    return result


def increments(current,previous):
    return {k:v-previous[k] for k,v in current.items() if k in previous and v>=previous[k]}


def pressure_signals(m,old,major_delta,dt):
    events=increments(m.get("events",{}),old.get("events",{}))
    hits=[k for k in ("oom","oom_kill","max","high","failcnt") if events.get(k,0)>0]
    delta_psi=increments(m.get("psi_total_us",{}),old.get("psi_total_us",{}))
    psi_scope=m.get("pressure_scope")
    fraction=delta_psi.get("some",0)/(dt*1e6) if dt else 0
    signals=[]
    if hits: signals.append("cgroup_memory_event")
    if psi_scope=="target_cgroup" and fraction>=0.01: signals.append("cgroup_memory_stall")
    if psi_scope=="host" and fraction>=0.01: signals.append("host_memory_stall")
    if major_delta>0: signals.append("process_major_fault")
    if m.get("current") is not None and m.get("limit") and m["current"]>=0.9*m["limit"]:
        signals.append("over_90_percent_limit")
    return signals,events,round(fraction,5)


class Summary:
    def __init__(self):
        self.count=0
        self.elapsed=0.
        self.cpu_time=0.
        self.alerts={}
        self.peak=0
        self.sample_peak=0
        self.phase_time=collections.Counter()
        self.last_precision={}

    def add(self,sample,native,dt):
        self.count+=1
        self.elapsed+=dt
        self.cpu_time+=dt*(sample["r_busy_cores"] or 0)
        m=sample["memory"]
        self.peak=max(self.peak,m.get("peak") or 0)
        self.sample_peak=max(self.sample_peak,m.get("current") or 0)
        for tid,rec in native.items():
            actor=sample["threads"].get(tid,{})
            if rec["lifecycle"]==1 and actor.get("cpu_part") is not None:
                self.phase_time[rec["phase"]]+=actor["cpu_part"]*dt
            event=rec.get("last_precision_event")
            if event:
                label=event["reason"]
                old=self.last_precision.get(label)
                if old is None or event["time_ms"]>old["time_ms"]:
                    self.last_precision[label]={**event,"tid":int(tid),"worker":rec["worker"]}
        for label in sample["signals"]:
            rec=self.alerts.setdefault(label,{"samples":0,"first":None,"latest":None})
            rec["samples"]+=1
            location=[{k:v.get(k) for k in ("tid","phase","worker","root","component","node","r","updated_ms")}
                      for v in native.values() if v["lifecycle"]==1][:32]
            observation={"time":sample["time"],"where":location,"current_bytes":m.get("current"),
                         "pressure_scope":m.get("pressure_scope"),"events_delta":sample["memory_events_delta"],
                         "r_busy_cores":sample["r_busy_cores"]}
            if rec["first"] is None: rec["first"]=observation
            rec["latest"]=observation

    def export(self):
        return {"samples":self.count,"seconds":round(self.elapsed,3),"mean_r_busy_cores":
            round(self.cpu_time/self.elapsed,3) if self.elapsed else None,
            "kernel_memory_peak_bytes":self.peak or None,"sampled_memory_peak_bytes":self.sample_peak or None,
            "sampled_phase_cpu_seconds":{k:round(v,2) for k,v in self.phase_time.items()},
            "memory_observations":self.alerts,"last_observed_precision_by_reason":self.last_precision}


def get_native(pipe):
    try:
        pipe.send(True)
        return pipe.recv()
    except (EOFError,BrokenPipeError,ConnectionResetError):
        raise RuntimeError("Native snapshot reader exited unexpectedly")


def watch(args):
    out,native_dir,pid=Path(args.out),Path(args.native_dir),args.pid
    if args.interval<0.05 or not 1<=args.ring_mib<=128: raise ValueError("Invalid sampling or ring limit")
    compute,observe=parse_cpus(args.compute_cpus),parse_cpus(args.monitor_cpus)
    if not compute or len(observe)!=2 or set(compute)&set(observe):
        raise ValueError("Need two monitor CPUs and a separate compute CPU set")
    if not native_dir.is_dir(): raise ValueError("Create native-dir for this run before starting")
    target=read_stat(PROC/str(pid)/"stat")
    if not target or target["state"]=="Z": raise RuntimeError("R process is absent or already a zombie")
    affinity=os.sched_getaffinity(pid)
    if set(compute)!=affinity:
        raise ValueError("Target CPU mask %s differs from requested %s" % (sorted(affinity),compute))
    if not set(observe).issubset(os.sched_getaffinity(0)):
        raise ValueError("Launch watcher on both requested monitoring CPUs")
    cg,version=resolve_memory_dir(pid,args.memory_dir)
    if cg is None: raise ValueError("Target memory cgroup unavailable; specify --memory-dir")
    topology={}
    for cpu in compute+observe:
        root=Path("/sys/devices/system/cpu")/("cpu%d"%cpu)/"topology"
        package,core=text(root/"physical_package_id").strip(),text(root/"core_id").strip()
        if package and core: topology[cpu]=[package,core]
    if len(set(tuple(p) for p in topology.values()))!=len(topology):
        raise ValueError("CPU selection includes SMT siblings of the same physical core")
    out.mkdir(exist_ok=False)
    meta={"pid":pid,"pid_start_ticks":target["start"],"started_utc":now(),"compute_cpus":compute,
          "monitor_cpus":observe,"topology":topology,"cgroup":str(cg),"cgroup_version":version,
          "interval_seconds":args.interval,"ring_mib_per_file":args.ring_mib}
    atomic_json(out/"run.json",meta)
    hz=os.sysconf("SC_CLK_TCK")
    ring=Ring(out,args.ring_mib*2**20)
    stop=[]
    for sig in (signal.SIGTERM,signal.SIGINT):
        signal.signal(sig,lambda signum,frame:stop.append(signum))
    ctx=multiprocessing.get_context("fork")
    parent,child=ctx.Pipe()
    helper=ctx.Process(target=native_sampler,args=(child,parent,observe[1],native_dir,pid),daemon=True)
    helper.start()
    child.close()
    os.sched_setaffinity(0,{observe[0]})
    summary=Summary()
    previous=None
    last_sample,last_native=None,{}
    state="observing"
    try:
        while not stop:
            stamp=time.monotonic()
            cur=read_stat(PROC/str(pid)/"stat")
            if not cur or cur["state"]=="Z" or cur["start"]!=meta["pid_start_ticks"]:
                state="target_exited_or_reaped"
                break
            native=get_native(parent)
            tasks=proc_tasks(pid)
            cores=core_ticks(compute+observe)
            mem=memory_snapshot(cg,version)
            own={x:read_stat(PROC/str(x)/"stat") for x in (os.getpid(),helper.pid)}
            dt=stamp-previous["stamp"] if previous else 0.
            oldm=previous["memory"] if previous else {}
            major=max(0,cur["major"]-previous["target"]["major"]) if previous else 0
            busy=round(max(0,cur["ticks"]-previous["target"]["ticks"])/(dt*hz),3) if dt else None
            signals,events,psi_f=pressure_signals(mem,oldm,major,dt)
            # Initial and exited tasks lack a matched interval. Process CPU uses
            # the thread-group counter and therefore includes those tasks.
            threads=task_activity(previous["tasks"] if previous else {},tasks,dt,hz)
            idle_count=0
            for tid,rec in native.items():
                if tid in threads:
                    threads[tid].update(phase=rec["phase"],worker=rec["worker"],
                                        root=rec["root"],node=rec["node"],life=rec["lifecycle"])
                    if rec["lifecycle"]==1 and rec["phase"] in ("pool_wait","root_cache_wait"):
                        idle_count+=1
                    prior=last_native.get(tid,{})
                    if prior.get("call")==rec["call"] and prior.get("worker")==rec["worker"]:
                        delta=increments(rec["counts"],prior["counts"])
                        important={k:v for k,v in delta.items() if v and k not in
                                   ("max_pending_siblings","pending_siblings","ready_jobs_last","pool_waiters_last")}
                        if important: threads[tid]["counters_delta"]=important
                    if rec.get("last_precision_event")!=prior.get("last_precision_event") and rec.get("last_precision_event"):
                        threads[tid]["precision"]=rec["last_precision_event"]
            if idle_count and ("cgroup_memory_event" in signals or "cgroup_memory_stall" in signals):
                signals.append("pool_wait_overlaps_cgroup_pressure")
            if any(rec.get("failure",{}).get("bad_alloc") for rec in native.values()):
                signals.append("native_worker_bad_alloc")
            core_busy={}
            for cpu,(total,used) in cores.items():
                old=previous["cores"].get(cpu) if previous else None
                if old and total>old[0]: core_busy[cpu]=round((used-old[1])/(total-old[0]),3)
            monitor_busy=task_activity(previous["own"] if previous else {},{k:v for k,v in own.items() if v},dt,hz)
            sample={"time":now(),"dt":round(dt,3),"r_busy_cores":busy,"threads":threads,
                    "host_core_busy":core_busy,"monitor_tasks":monitor_busy,"memory":mem,
                    "memory_events_delta":events,"process_major_faults_delta":major,
                    "PSI_some_fraction":psi_f,"signals":signals}
            summary.add(sample,native,dt)
            ring.write(sample)
            last_sample,last_native=sample,native
            atomic_json(out/"status.json",{"state":state,"summary":summary.export(),"sample":sample,"native":native})
            previous=dict(stamp=stamp,memory=mem,cores=cores,tasks=tasks,target=cur,own={k:v for k,v in own.items() if v})
            while not stop and time.monotonic()<stamp+args.interval:
                time.sleep(min(0.2,max(0,stamp+args.interval-time.monotonic())))
        if stop: state="monitor_received_signal_%s"%stop[0]
        # Read one more native image after target termination and keep cgroup OOM
        # events that may have incremented since the last sampling interval.
        last_native=get_native(parent) or last_native
        final_memory=memory_snapshot(cg,version)
        final_delta=increments(final_memory.get("events",{}),(last_sample or {}).get("memory",{}).get("events",{}))
        atomic_json(out/"status.json",{"state":state,"ended_utc":now(),"summary":summary.export(),
                    "sample":last_sample,"native":last_native,"final_memory":final_memory,
                    "final_event_deltas":final_delta})
    finally:
        parent.close()
        helper.join(timeout=2)
        if helper.is_alive(): helper.terminate(); helper.join(timeout=2)


def report(args):
    out=Path(args.out)
    meta=json.loads((out/"run.json").read_text())
    status=json.loads((out/"status.json").read_text())
    s=status["summary"]
    current=status.get("sample") or {}
    print("UTC",current.get("time"),"status",status["state"],"target PID",meta["pid"])
    print("Compute CPUs",meta["compute_cpus"],"monitor CPUs",meta["monitor_cpus"],
          "mean busy compute cores",s["mean_r_busy_cores"])
    m=status.get("final_memory") or current.get("memory",{})
    print("Memory scope",m.get("scope"),"peak bytes",m.get("peak") or s["sampled_memory_peak_bytes"],
          "limit bytes",m.get("limit"),"signals",list(s["memory_observations"]),
          "final cgroup event increments",status.get("final_event_deltas",{}))
    print("Latest CPU busy fractions on selected cores (host)",current.get("host_core_busy",{}))
    print("Two telemetry processes (TID, CPU fraction, last CPU)",current.get("monitor_tasks",{}))
    print("Native worker | OS tid | CPU core-equivalents in latest interval | last CPU | stage | range")
    native=status.get("native",{})
    for tid,rec in sorted(native.items(),key=lambda kv:(-1 if kv[1]["worker"] is None else kv[1]["worker"])):
        t=current.get("threads",{}).get(tid,{})
        print(rec["worker"],tid,t.get("cpu_part"),t.get("last_cpu"),rec["phase"],rec["r"],"lifecycle",rec["lifecycle"])
        if rec.get("failure"): print("Native worker failure",tid,rec["failure"])
    print("Latest sampled precision cases",json.dumps(s["last_observed_precision_by_reason"]))
    for name in ("visits","exact_endpoint_cpp","raw_wide_move_degrees","ratio_word","ratio_limbs","ratio_cpp",
                 "bins_limbs","bins_other","snapshot_budget_replays","sampled_proven_wide_products",
                 "legacy_comparisons","legacy_proven_wide","worker_bad_alloc",
                 "prefix_sweep_entries","prefix_sweep_leaves","prefix_sweep_visits",
                 "recorded_leaves","worker_new_partitions","deep_forks","deep_children",
                 "bucket_checked_rows","bucket_rows","bucket_offered","bucket_retained",
                 "clean_direct_rows","clean_direct_candidates","clean_direct_zero_source","clean_direct_splits",
                 "pending_rows","pending_edits","pending_old_groups","pending_new_slots"):
        print(name,sum(rec["counts"].get(name,0) for rec in native.values()))
    for name in (*V3_COUNT.values(), *V4_COUNT.values(), *V5_COUNT.values(), *V6_COUNT.values(), *V7_COUNT.values(), *V9_COUNT.values(), *V10_COUNT.values()):
        samples = [rec["counts"][name] for rec in native.values() if name in rec["counts"]]
        if samples: print(name,max(samples) if name == "multi_plan_optional_peak_bytes" else sum(samples))


def main():
    if sys.argv[1:2]==["progress"]:
        from mml_progress import main as progress_main
        del sys.argv[1]
        return progress_main()
    ap=argparse.ArgumentParser(description=__doc__)
    cmd=ap.add_subparsers(dest="command",required=True)
    h=cmd.add_parser("watch")
    h.add_argument("--pid",type=int,required=True)
    for flag in ("compute-cpus","monitor-cpus","native-dir","out"): h.add_argument("--"+flag,required=True)
    h.add_argument("--memory-dir")
    h.add_argument("--interval",type=float,default=2.)
    h.add_argument("--ring-mib",type=int,default=2)
    r=cmd.add_parser("report"); r.add_argument("--out",required=True)
    args=ap.parse_args()
    if args.command=="watch": watch(args)
    else: report(args)


if __name__=="__main__":
    main()

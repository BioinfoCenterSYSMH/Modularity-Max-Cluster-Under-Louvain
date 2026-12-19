"""Headroom and worker selection. All byte estimates are planning values."""
from __future__ import annotations
from statistics import median
from numbers import Real
import math
import json
import os
import time
import subprocess
import psutil
import numpy as np
from ._inputs import default_workers,integer,limit
from ._limits import snapshot
from ._rational import rational

MIB = 1024**2


def _budget(mb):
    if mb is None:
        return None
    if isinstance(mb,(bool,np.bool_)) or not isinstance(mb,Real) or not math.isfinite(mb) or mb<=0:
        raise ValueError("memory_limit_mb must be positive and finite or None")
    return int(float(mb)*MIB)


def memory_plan(n_cells, n_edges, *, workers=None, memory_limit_mb=None,
                expected_partitions=None, storage="auto",louvain_engine="simple",r_max=math.inf):
    """Plan a fresh run. n_edges counts positive, non-diagonal undirected edges.

    memory_limit_mb is the extra memory allowance in MiB, including graph staging
    and the process dedicated to calculation. A 20% reserve is applied for planning.
    expected_partitions is a scenario, not a cap on the returned partitions.
    r_max sets the horizon for the Simple finite-window scenario. Neither the
    scenario nor the storage mode changes the resolutions that are enumerated.
    """
    n=integer(n_cells,"n_cells")
    m=integer(n_edges,"n_edges",0,high=n*(n-1)//2)
    w=integer(workers,"workers") if workers is not None else default_workers()
    if storage not in ("auto","memory","disk"):
        raise ValueError("storage must be 'auto', 'memory' or 'disk'")
    if louvain_engine not in ("simple","seurat"):
        raise ValueError("Unknown engine")
    if storage=="disk" and louvain_engine!="simple":
        raise ValueError("Disk-backed enumeration currently requires Simple Louvain.")
    cap=_budget(memory_limit_mb)
    s=snapshot()
    budget=min(s["available_bytes"],cap if cap is not None else s["available_bytes"])
    usable=budget*4//5
    # Sparse staging and native adjacency are separate from output storage.
    # Scale the latter with the number of distinct partitions, not their K.
    staging=144*m+160*n
    graph=12*MIB+480*m+192*n
    per_worker=2*MIB+240*m+3072*n
    end=limit(r_max,"r_max",allow_inf=True)
    horizon=None if end=="Inf" else rational(end)
    # A planning model only. A sparse graph's edge thresholds often span a
    # wider range than a short finite query. Use mean degree for the slope
    # and a square-root buffer for changes close to zero. A dense graph or a
    # long horizon smoothly returns to the full-path scenario. Highly uneven
    # thresholds are possible, so the child guard and exact retries stay on.
    if expected_partitions is not None:
        count,model=integer(expected_partitions,"expected_partitions",0),"supplied"
    elif horizon==0 or (m==0 and louvain_engine=="simple"):
        count,model=1,"singleton_query" if horizon==0 else "edgeless"
    elif horizon is not None and louvain_engine=="simple":
        scale=math.isqrt(n-1)+1+math.ceil(horizon*(2*m)/n)
        count,model=5*min(n,scale),"finite_window"
    else:
        count,model=5*n,"full_path"
    resident_columns=count*(4*n+1536)
    direct=resident_columns*(2 if louvain_engine=="simple" else 4)
    max_workers=min(w,s["logical_cpus"])
    # Prefer an uncut run whenever its profile leaves room for useful workers.
    base=staging+graph
    direct_count=max(0,min(max_workers,(usable-base-direct)//per_worker))
    mode=storage
    if storage=="auto":
        mode="disk" if louvain_engine=="simple" and direct_count<1 else "memory"
    # If the working-set estimate already consumes the nominal allowance,
    # dividing by the tiny residual would force hundreds of child restarts.
    # Start with a guarded slice and only subdivide ranges that need it.
    room=max(1,usable-base-per_worker,usable//5)
    recommended=max(1,min(65536,(direct+room-1)//room))
    parts=max(4,min(256,2*recommended,max(8,count)))
    out=direct if mode=="memory" else math.ceil(direct/parts)
    fit=max(0,min(max_workers,(usable-base-out)//per_worker))
    alerts=[]
    if direct_count<1:
        alerts.append("Full path may exceed the planning allowance. The number of distinct partitions is unknown before enumeration.")
    if base+per_worker>usable:alerts.append("Even a single worker may need more memory than planned.")
    if (louvain_engine=="seurat" and direct_count<1):
        alerts.append("Seurat and Leiden use the in-memory raw and final matrices.")
    if recommended>parts and mode=="disk":
        alerts.append("Very large output scenario. Individual intervals may need further subdivision.")
    return dict(n_cells=n,n_edges=m,workers_requested=w,cpu_limit=s['logical_cpus'],
                scenario_model=model,r_max=end,engine=louvain_engine,planner_version="0.3.1b15",
                workers=max(1,fit),storage=mode,requested_storage=storage,parts=parts,
                memory_sources=s["sources"]["bounds_bytes"],
                requested_budget_mib=None if cap is None else cap/MIB,available_bytes=s['available_bytes'],
                budget_bytes=budget,planning_bytes=usable,estimated_staging=staging,
                estimated_graph=graph,estimated_per_worker=per_worker,scenario_partitions=count,
                scenario_supplied=expected_partitions is not None,scenario_membership_bytes=4*n*count,
                estimated_peak_bytes=base+max(1,fit)*per_worker+out,
                predicted_workers_fit=fit,alerts=alerts,
                qualification="Planning estimates only. Parent allocations, memory maps and system load can exceed them.")


class _Pressure(MemoryError):
    pass


def _valid_measurement(prior,mode,workers):
    """Only completed, ordered calls can affect resource decisions."""
    try:
        runs=prior["runs"]
        if not isinstance(runs,list) or not runs or not all(isinstance(x,dict) for x in runs):return False
        if not all(isinstance(prior[k],Real) and not isinstance(prior[k],bool)
                   for k in ("elapsed_seconds","observed_extra_bytes")):return False
        duration=float(prior["elapsed_seconds"])
        high=integer(prior["observed_extra_bytes"],"historical RSS",1,high=2**63-1)
        if not math.isfinite(duration) or not 0<duration<1e18:return False
        if mode=="memory":
            if len(runs)!=1 or runs[0]["mode"]!="full":return False
            used=runs
        else:
            if runs[0]["mode"]!="plan":return False
            used=runs[1:]
            if not used or any(x["mode"]!="tile" for x in used):return False
        last=0
        total=0
        width=0
        for i,x in enumerate(used):
            if last is None or rational(x["lower"])!=last:return False
            end=None if x["upper"]=="Inf" else rational(x["upper"])
            if end is not None and (end<last or (end==last and len(used)>1)):return False
            last=end
            integer(x["columns"],"historical output count",0)
            integer(x["peak_rss"],"historical RSS",0,high=high)
            if not isinstance(x["seconds"],Real) or isinstance(x["seconds"],bool):return False
            if not 0<=x["seconds"]<=duration:return False
            total+=x["seconds"]
            width=max(width,integer(x["workers"],"historical worker count",0))
        return width==workers and 0<total<=duration+1e-6*len(used)
    except (ValueError,TypeError,KeyError,OverflowError):
        return False


def apply_history(plan, history, task):
    """Reuse compatible measurements; never change a user's result contract."""
    plan.update(task_digest=task,selection="estimated",history_runs=0)
    if history is None:return []
    options={}
    accepted=[]
    for prior in history:
        if not isinstance(prior,dict):raise ValueError("history expects previous memory_plan dictionaries")
        if prior.get("task_digest")!=task:continue
        if (prior.get("n_cells")!=plan["n_cells"] or prior.get("n_edges")!=plan["n_edges"]
            or prior.get("engine",plan["engine"])!=plan["engine"]
            or prior.get("planner_version","0.3.1b14") not in ("0.3.1b14","0.3.1b15")):continue
        mode=prior.get("storage")
        if mode not in ("disk","memory") or plan["requested_storage"] not in ("auto",mode):continue
        if mode=="disk" and plan["engine"]!="simple":continue
        try:workers=integer(prior.get("actual_workers"),"historical worker count",0)
        except (ValueError,TypeError,OverflowError):continue
        if workers==0 or workers>min(plan["cpu_limit"],plan["workers_requested"]):continue
        if not _valid_measurement(prior,mode,workers):continue
        t=float(prior["elapsed_seconds"])
        peak=float(prior["observed_extra_bytes"])
        accepted.append(prior)
        options.setdefault((mode,workers),[]).append((t,peak))
        plan["history_runs"]+=1
    viable=[(median(x for x,_ in sample),max(y for _,y in sample),mode,w)
            for (mode,w),sample in options.items() if max(y for _,y in sample)<=plan["planning_bytes"]]
    if viable:
        time_estimate,peak,mode,w=min(viable)
        plan.update(scenario_alerts=plan["alerts"],alerts=[],scenario_peak_bytes=plan["estimated_peak_bytes"])
        plan.update(storage=mode,workers=w,selection="fastest_measured",estimated_peak_bytes=int(peak),
                    predicted_seconds=time_estimate,predicted_workers_fit=w)
    return accepted


class Supervisor:
    """Isolate the numerical solver. Reevaluate the budget before every tile."""
    def __init__(self,mb):
        self.cap=_budget(mb)
        self.process=psutil.Process()
        self.start=self.process.memory_info().rss
        self.peaks=[]
        self.guards=set()
        self.retries=0
        self.events=[]
        self.last_fit=None
        self.concurrency_limit=None
        self.tile_peak=0
        self.high=0
        self.started=time.monotonic()

    def limits(self):
        r=snapshot()
        spare=r["available_bytes"]
        if self.cap is not None:
            spare=min(spare,self.cap-max(0,self.process.memory_info().rss-self.start))
        addr=r["sources"].get("current_process_as_remaining_bytes")
        return max(0,spare),r["logical_cpus"],addr

    def parent_check(self,need,stage):
        spare,_,addr=self.limits()
        if need>min(4*spare//5,addr if addr is not None else spare):
            raise MemoryError(f"{stage} may require {need/MIB:.1f} MiB. Reduce the graph or raise the memory budget.")

    def choose(self,plan,extra=0):
        spare,cores,_=self.limits()
        active=min(cores,plan["workers_requested"])
        if plan.get("selection")=="fastest_measured":active=min(active,plan["workers"])
        if self.concurrency_limit is not None:active=min(active,self.concurrency_limit)
        # A higher observed peak lowers the next allocation. With spare
        # headroom, grow by at most one worker at a time after the first tile.
        # Account for a full new worker and a 25% cushion on measured RSS.
        fixed=plan["estimated_graph"]
        incremental=plan["estimated_per_worker"]
        available=spare*4//5-extra
        fit=(available-fixed)//incremental
        if self.last_fit is not None:
            rss,used=self.last_fit
            if used>0 and rss>0:
                room=available-self.tile_peak*5//4
                if room>=0:fit=used+min(1,room//incremental)
                else:fit=min(fit,used-1)
        return max(1,min(active,fit))

    def pressure(self,workers):
        self.retries+=1
        # A failed tile must not cause the same failed width to be attempted
        # from scratch on each subsequent interval.
        self.concurrency_limit=max(1,workers//2)
        self.last_fit=None

    def invoke(self,executable,folder,request):
        spare,_,_=self.limits()
        guard=min(2**63-1,spare*9//10)
        if guard<8*MIB:raise _Pressure("Not enough headroom for a native MML worker.")
        payload={**request,"worker_bytes":guard}
        (folder/"request.json").write_text(json.dumps(payload,allow_nan=False),encoding="utf8")
        t0=time.monotonic()
        env=dict(os.environ)
        if os.name=="posix":
            env.setdefault("MALLOC_ARENA_MAX","2")
        with (folder/"stderr.log").open("wb") as err:
            child=subprocess.Popen([str(executable)],cwd=folder,stdout=subprocess.DEVNULL,stderr=err,
                                  env=env,creationflags=getattr(subprocess,"CREATE_NO_WINDOW",0))
            peak=0
            try:
                try:
                    p=psutil.Process(child.pid)
                    while child.poll() is None:
                        mem=p.memory_info()
                        peak=max(peak,mem.rss,getattr(mem,"peak_wset",0))
                        if mem.rss>guard:
                            raise _Pressure("MML native worker reached its memory guard.")
                        time.sleep(.025)
                except psutil.NoSuchProcess:
                    pass
                code=child.wait()
            finally:
                if child.poll() is None:
                    child.terminate()
                    child.wait()
                self.peaks.append(peak)
        if code:
            msg=(folder/"stderr.log").read_text(encoding="utf8",errors="replace").strip()
            if code in (72,-9,0xC0000017) or "bad_alloc" in msg or "Resource temporarily unavailable" in msg:
                raise _Pressure(msg or f"MML worker stopped under possible memory pressure ({code}).")
            raise ValueError(msg or f"MML worker exited with status {code}")
        path=folder/"result.json"
        # JSON has higher decoded overhead than the binary column file.
        self.parent_check(6*path.stat().st_size,"Reading score and interval metadata")
        out=json.loads(path.read_bytes())
        self.guards.add(out["worker_guard"])
        used=out["search_plan"]["effective_workers"]
        if request.get("task")=="tile":
            self.last_fit=(peak,used)
            self.tile_peak=max(self.tile_peak,peak)
        self.events.append(dict(mode=request.get("task","full"),workers=used,
                                lower=request.get("lower","0"),upper=request["r_max"],
                                peak_rss=peak,seconds=time.monotonic()-t0,
                                guard_bytes=guard,columns=out["membership"]["cols"]))
        self.high=max(self.high,peak+max(0,self.process.memory_info().rss-self.start))
        return out

    def describe(self,plan):
        return {**plan,"worker_guards":sorted(self.guards),"retries":self.retries,
                "sampled_worker_peak_bytes":max(self.peaks,default=0),"runs":self.events,
                "observed_extra_bytes":max(self.high,self.process.memory_info().rss-self.start),
                "actual_workers":max((r["workers"] for r in self.events if r["mode"]!="plan"),default=0),
                "elapsed_seconds":time.monotonic()-self.started}

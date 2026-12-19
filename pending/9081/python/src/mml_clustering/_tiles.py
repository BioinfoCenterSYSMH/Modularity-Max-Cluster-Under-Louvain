"""Exact ordered disk merge of independent Simple Louvain interval calls."""
from __future__ import annotations
from contextlib import closing
from collections import deque
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import shutil
import sqlite3
import tempfile
import numpy as np
import pandas as pd
from scipy import sparse
from .memory import MIB


class _Merge:
    """Only one membership column plus the score and interval index stay resident."""
    def __init__(self,db,stream,n,sup):
        self.db,self.f,self.n,self.sup=db,stream,n,sup
        self.intervals={k:[] for k in ["partition","lower","upper","lower_closed","upper_closed"]}
        self.scores={k:[] for k in ["modularity","modularity_exact","is_max"]}
        self.sizes=[]
        self.best=None
        db.executescript("""
            PRAGMA temp_store=FILE;
            PRAGMA cache_size=-2048;
            PRAGMA mmap_size=0;
            CREATE TABLE ids(digest BLOB, pid INTEGER PRIMARY KEY);
            CREATE INDEX by_digest ON ids(digest);
        """)

    def identify(self,column,score,value):
        key=hashlib.sha256(column).digest()
        for pid, in self.db.execute("SELECT pid FROM ids WHERE digest=?",(key,)):
            self.f.seek((pid-1)*self.n*4)
            if self.f.read(self.n*4)==column:
                if self.scores["modularity_exact"][pid-1]!=score:
                    raise ValueError("Conflicting exact scores for a repeated partition.")
                return pid
        pid=len(self.sizes)+1
        q=Fraction(score) if score is not None else None
        if q is not None and (self.best is None or q>self.best):
            self.best=q
        self.db.execute("INSERT INTO ids VALUES(?,?)",(key,pid))
        self.f.seek(0,2)
        self.f.write(column)
        self.sizes.append(int(np.frombuffer(column,dtype=np.int32).max()))
        self.scores["modularity"].append(value)
        self.scores["modularity_exact"].append(score)
        return pid

    def add(self,out,folder,lo,hi,closed,capped):
        data=out["membership"];ncol=data["cols"]
        if data["rows"]!=self.n or ncol!=len(out["scores"]["modularity_exact"]):
            raise ValueError("Tile axis mismatch")
        part=folder/data["file"]
        if part.stat().st_size!=4*self.n*ncol:
            raise ValueError("Truncated membership block")
        if shutil.disk_usage(Path(self.f.name).parent).free < part.stat().st_size+MIB:
            raise OSError("Not enough free space to append a disk tile")
        pos=lo
        previous_closed=False
        ids=[None]
        with part.open("rb") as stream:
            for j in range(ncol):
                v=stream.read(4*self.n)
                ids.append(self.identify(v,out["scores"]["modularity_exact"][j],out["scores"]["modularity"][j]))
        t=self.intervals
        for j,l,h,lc,hc in zip(*(out["intervals"][key] for key in t),strict=True):
            if j<1 or j>=len(ids):raise ValueError("Invalid tile partition index.")
            a,b=Fraction(l),Fraction(h) if h!="Inf" else None
            if pos is None or a<pos or (a==pos and previous_closed and lc):
                raise ValueError("Overlapping tile intervals.")
            if not capped and (a!=pos or bool(lc)==previous_closed):
                raise ValueError("Gap in an uncapped tile.")
            if (b is None and hc) or (b is not None and (b<a or b==a and not(lc and hc))):
                raise ValueError("Invalid tile endpoints.")
            if hi is not None and (b is None or b>hi or b==hi and hc and not closed):
                raise ValueError("Interval escaped its tile.")
            pos,previous_closed=b,bool(hc)
            pid=ids[j]
            if t["partition"] and t["partition"][-1]==pid and t["upper"][-1]==l and (t["upper_closed"][-1] or lc):
                t["upper"][-1]=h
                t["upper_closed"][-1]=hc
            else:
                for key,v in zip(t,(pid,l,h,lc,hc)):
                    t[key].append(v)
        if not capped and (pos!=hi or previous_closed!=closed):
            raise ValueError("Uncovered tile endpoint.")
        self.db.commit()
        self.f.flush()

    def finish(self,base):
        ok=[Fraction(q)==self.best if q is not None else None for q in self.scores["modularity_exact"]]
        self.scores["is_max"]=ok
        low=minimum=approx=chosen=witness=pid=None
        status="undefined_modularity" if self.sizes else "no_eligible_partition"
        for j,l,h,lc in zip(*(self.intervals[k] for k in ("partition","lower","upper","lower_closed"))):
            if not ok[j-1]:continue
            low,chosen=l,j
            if lc:
                status,minimum,approx,pid,witness="minimum_attained",l,float(Fraction(l)),j,l
            else:
                status="open_infimum"
                witness=str(Fraction(l)+1 if h=="Inf" else (Fraction(l)+Fraction(h))/2)
            break
        rec=dict(status=[status],recommended_resolution=[minimum],recommended_resolution_numeric=[approx],
                 partition=[pid],infimum=[low],representative_resolution=[witness],representative_partition=[chosen])
        base.update(scores=self.scores,intervals=self.intervals,recommendation=rec,
                    membership=dict(file="members.bin",rows=self.n,cols=len(self.sizes)),cluster_counts=self.sizes)
        return base


def _historic_cuts(history,identity,meta,parts):
    """Use earlier completed tiles solely to change the workload distribution."""
    if history is None or meta['initial_plan']['requested']!='auto' or parts<2:return None
    stop=meta['scan_r_max'][0]
    if stop is None:return None
    top=Fraction(meta['singleton_tail_start'])
    if stop!="Inf":top=min(top,Fraction(stop))
    if top<=0:return None
    for record in history:
        if record.get("task_digest")!=identity or record["storage"]!="disk":continue
        pieces=[r for r in record["runs"] if r["mode"]=="tile" and Fraction(r["lower"])<top]
        if len(pieces)<2:continue
        times=sum(max(0,v["seconds"]) for v in pieces)
        counts=sum(v["columns"] for v in pieces)
        if not times:continue
        cumulative=0
        j=1
        cuts=set()
        for tile in pieces:
            left=Fraction(tile["lower"])
            right=top if tile["upper"]=="Inf" else min(top,Fraction(tile["upper"]))
            cost=.65*max(0,tile["seconds"])/times+.35*(tile["columns"]/counts if counts else 1/len(pieces))
            if cost==0:continue
            while j<parts and j/parts<=cumulative+cost:
                portion=min(1,max(0,(j/parts-cumulative)/cost))
                point=left+(right-left)*Fraction(portion).limit_denominator(10**8)
                if 0<point<top:cuts.add(point)
                j+=1
            cumulative+=cost
        if stop=="Inf" or Fraction(stop)>top:cuts.add(top)
        if cuts:return [str(r) for r in sorted(cuts)]
    return None


def tiled(folder,executable,request,plan,sup,output_dir,parts,history=None):
    """Plan once, preserve the exact bound, and split only failed, uncommitted work."""
    out=sup.invoke(executable,folder,{**request,"task":"plan","parts":parts,"workers":1})
    meta=out["search_plan"]
    end=meta["scan_r_max"][0]
    cuts=_historic_cuts(history,plan["task_digest"],meta,parts)
    meta["disk_strategy"]="observed_tile_cost" if cuts else "thresholds_and_width"
    if cuts is None:cuts=meta["disk_cuts"]
    meta["disk_cuts"]=cuts
    todo=deque()
    if end is not None:
        bounds=["0",*cuts,end]
        for j,(l,h) in enumerate(zip(bounds,bounds[1:])):
            todo.append((Fraction(l),None if h=="Inf" else Fraction(h),
                         bool(j==len(bounds)-2 and meta["scan_upper_closed"]),0))
    max_used=0
    count=0
    root=Path(output_dir).expanduser().resolve() if output_dir is not None else None
    if root is not None:root.mkdir(parents=True,exist_ok=True)
    dest=Path(tempfile.mkdtemp(prefix="mml-path-",dir=root))
    try:
        with closing(sqlite3.connect(folder/"index.sqlite")) as db,(dest/"members.bin").open("x+b") as f:
            merge=_Merge(db,f,request["n"],sup)
            while todo:
                lo,hi,closed,depth=todo.popleft()
                w=sup.choose(plan,plan["scenario_partitions"]*(8*request["n"]+3072)//parts//(2**depth))
                while True:
                    args={**request,"task":"tile","splits":[],"lower":str(lo),
                          "r_max":"Inf" if hi is None else str(hi),"closed":closed,"workers":w}
                    try:
                        block=sup.invoke(executable,folder,args)
                    except MemoryError as exc:
                        sup.retries+=1
                        if w>1:
                            w=max(1,w//2)
                            continue
                        top=min(hi,Fraction(meta["singleton_tail_start"])) if hi is not None else Fraction(meta["singleton_tail_start"])
                        if depth>=12 or sup.retries>=128 or lo>=top:
                            raise MemoryError("One Simple tile still exceeds available memory after reducing concurrency.") from exc
                        mid=(lo+top)/2
                        todo.appendleft((mid,hi,closed,depth+1))
                        todo.appendleft((lo,mid,False,depth+1))
                        break
                    if block['k']!=out['k'] or block['projected']!=out['projected']:
                        raise ValueError("Encoding changed between tiles.")
                    merge.add(block,folder,lo,hi,closed,bool(request["cap"]))
                    for key in ("inheritance_candidates","inherited_stays","root_threshold_stays","root_multicell_stays"):
                        meta[key]=int(meta[key])+int(block["search_plan"][key])
                    max_used=max(max_used,block["search_plan"]["effective_workers"])
                    count+=1
                    del block
                    break
            out=merge.finish(out)
        meta["effective_workers"]=max_used
        meta["scan_split_points"]=[r["lower"] for r in sup.events if r["mode"]=="tile"][1:]
        out["splits"]=meta["scan_split_points"]
        meta["scheduler"]={"mode":"disk_tiles","tiles":count}
        return out,dest
    except BaseException:
        # dest is exclusively owned by this call; output_dir itself is untouched.
        shutil.rmtree(dest,ignore_errors=True)
        raise


def persist(dest,out,settings,graph):
    if graph is not None:sparse.save_npz(dest/"auto_graph.npz",graph)
    header={"format":"mml-simple-disk-v1","settings":settings,"has_graph":graph is not None,
            "result":{k:out[k] for k in ("membership","scores","recommendation","intervals","cluster_counts")}}
    tmp=dest/"incomplete.json"
    with tmp.open("w",encoding="utf8") as h:
        json.dump(header,h,allow_nan=False)
    tmp.replace(dest/"index.json")


def open_result(directory):
    """Open a local disk-backed result. Keep the directory while its tables are in use."""
    from .result import result_tables
    root=Path(directory).resolve()
    head=json.loads((root/"index.json").read_bytes())
    if head.get("format")!="mml-simple-disk-v1":raise ValueError("Unknown MML disk archive.")
    record=head["result"]
    m=record["membership"]
    settings=head["settings"]
    settings["disk_directory"]=str(root)
    names=pd.Index(settings["vertex_order"],dtype=object)
    if (m["file"]!="members.bin" or m["rows"]!=len(names) or m["cols"]!=len(record["cluster_counts"])
        or (root/"members.bin").stat().st_size!=4*m["rows"]*m["cols"]):
        raise ValueError("MML disk archive is incomplete.")
    graph=sparse.load_npz(root/"auto_graph.npz") if head["has_graph"] else None
    return result_tables(root,record,names,settings,graph,None,{})

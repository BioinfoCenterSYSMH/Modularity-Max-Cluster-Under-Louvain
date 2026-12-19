"""MML on SciPy matrices and AnnData objects."""
import logging
import hashlib
import json
import math
import os
from pathlib import Path
import tempfile
import warnings

import numpy as np
from scipy import sparse

from ._inputs import default_workers, graph_arrays, integer, limit, sequence, seurat_parameters
from .result import result_tables
from .memory import Supervisor, memory_plan, apply_history
from ._tiles import tiled, persist


def enumerate_louvain(data, *, graph=None, cell_names=None, k=None, weights="auto",
                      split_points="auto", r_max=math.inf, workers=None, max_clusters=101,
                      louvain_engine="simple", simple_control=None, seurat_control=None,
                      storage="auto", output_dir=None, memory_limit_mb=None, disk_parts=None,
                      expected_partitions=None, history=None):
    """Enumerate reachable partitions of a fixed SNN over the requested resolution range.

    Pass a square symmetric SciPy sparse matrix, a dense array, or an AnnData object
    with its SNN in .obsp[graph]. The row order sets the cell visit order.
    For all cluster counts set max_clusters=math.inf. Exact limits and queries
    may be strings such as "1/3". The result contains pandas tables, including
    the exact interval boundaries and classical modularity of every retained partition.
    Simple automatically estimates initial split points from the graph. Set
    split_points=None to start with a single interval or pass exact manual cuts.
    Workers can share branches created within any initial interval. Seurat
    retains its default split points 0.5, 1 and 2.
    Seurat algorithm 1, 2 or 4 is selected with louvain_engine="seurat" and
    seurat_control={"algorithm": ...}. Call result.store(adata) to persist in .uns.
    storage='auto' prefers RAM when the estimated full output fits. For Simple,
    storage='disk' returns a read-only memory-mapped membership frame. output_dir
    names a parent for a fresh persistent result directory. memory_limit_mb is
    an additional working budget in MiB. expected_partitions is a planning estimate,
    never an enumeration cutoff. disk_parts controls the initial number of disk
    intervals. Pass history=[previous.settings["memory_plan"], ...] for a
    same-task comparison of feasible measured options. Memory planning
    cannot guarantee a peak.
    """
    if louvain_engine not in ("simple","seurat"):
        raise ValueError("louvain_engine must be 'simple' or 'seurat'")
    active = simple_control if louvain_engine=="simple" else seurat_control
    c = dict({} if active is None else active)
    graph = c.pop("graph",graph)
    if louvain_engine=="seurat":
        alias = c.pop("graph.name",c.pop("graph_name",None))
        if alias is not None:
            if graph is not None and graph!=alias:
                raise ValueError("graph and graph_name refer to different matrices")
            graph = alias
    k = c.pop("k",k)
    weights = c.pop("weights",weights)
    splits = [limit(v,"split_points") for v in sequence(c.pop("split_points",split_points))]
    upper = limit(c.pop("r_max",r_max),"r_max",allow_inf=True)
    workers = c.pop("workers",workers)
    workers = default_workers() if workers is None else integer(workers,"workers")
    max_clusters = c.pop("max_clusters",max_clusters)
    supervisor=Supervisor(memory_limit_mb)
    if disk_parts is not None:disk_parts=integer(disk_parts,"disk_parts",1,65536)
    # Reject excessive graph staging before making the CSR copy.
    probe=data
    if hasattr(data,"obsp"):
        key=graph
        if key is None:
            choices=[q for q in data.obsp if q.lower().endswith("snn")]
            key="RNA_snn" if "RNA_snn" in choices else choices[0] if len(choices)==1 else None
        probe=data.obsp[key] if key is not None else None
    if sparse.issparse(probe):
        supervisor.parent_check(60*probe.nnz+128*probe.shape[0],"Sparse graph staging")
    elif isinstance(probe,np.ndarray) and probe.ndim==2:
        supervisor.parent_check(8*probe.size+60*np.count_nonzero(probe),"Dense graph staging")
    names, graph, edges, values, types, diagonal = graph_arrays(data,graph,cell_names)
    n = len(names)
    resources=memory_plan(n,len(types),workers=workers,memory_limit_mb=memory_limit_mb,
                          storage=storage,louvain_engine=louvain_engine,expected_partitions=expected_partitions,
                          r_max=upper)
    workers=resources["workers"]
    cap = 0 if max_clusters==math.inf else integer(max_clusters,"max_clusters")
    if weights not in ("auto","jaccard","stored") or (weights=="stored" and k is not None):
        raise ValueError("Choose auto, jaccard, or stored; omit k for stored weights")
    if k is None:
        used = 0
    elif weights=="auto":
        if (isinstance(k,(bool,np.bool_)) or not isinstance(k,(int,float,np.integer,np.floating)) or k<1
                or (isinstance(k,(float,np.floating)) and not float(k).is_integer())):
            raise ValueError("k must be a positive integer")
        used = int(min(k,65536))
    else:
        used = integer(k,"k")
    request = dict(n=n, k=used, weights=weights, cap=cap if cap<n else 0, engine=louvain_engine,
                   splits=splits,r_max=upper,workers=workers)
    headers, extra, verbose = None,{},False
    if louvain_engine=="seurat":
        headers, extra, verbose = seurat_parameters(c,n,request)
    elif c:
        raise ValueError("Unknown Simple controls: "+", ".join(c))

    identity={x:v for x,v in request.items() if x!="workers"}
    sign=hashlib.sha256(json.dumps(identity,sort_keys=True,allow_nan=False).encode())
    for array in (edges.row,edges.col,values,types,diagonal,*extra.values()):
        v=np.ascontiguousarray(array)
        sign.update(str((v.size,v.dtype.str)).encode("ascii"))
        sign.update(v)
    if history is not None:history=list(history)
    history=apply_history(resources,history,sign.hexdigest())
    if disk_parts is not None:
        resources["parts"]=disk_parts
    if resources["alerts"]:
        warnings.warn(" ".join(resources["alerts"]),RuntimeWarning,stacklevel=2)
    if resources["estimated_graph"]>resources["planning_bytes"] and resources["selection"]!="fastest_measured":
        raise MemoryError("Estimated graph workspace alone exceeds the planning budget.")
    request["workers"]=resources["workers"]
    work_root=None
    if output_dir is not None:
        work_root=Path(output_dir).expanduser().resolve()
        work_root.mkdir(exist_ok=True,parents=True)
    executable = Path(__file__).with_name("mml-worker.exe" if os.name=="nt" else "mml-worker")
    with tempfile.TemporaryDirectory(prefix="mml-",dir=work_root) as tmp:
        folder = Path(tmp)
        for key, v in dict(i=edges.row+1,j=edges.col+1,type=types+1,**extra).items():
            np.asarray(v,dtype=np.int32).tofile(folder/(key+".bin"))
        values.astype(np.float64,copy=False).tofile(folder/"weight.bin")
        if request.get("algorithm")==4:
            (diagonal>0).astype(np.int32).tofile(folder/"diagonal.bin")
        dest=None
        mode=resources["storage"]
        if mode=="memory":
            while True:
                try:
                    out=supervisor.invoke(executable,folder,request)
                    label_bytes=sum(p.stat().st_size for p in folder.glob("path*.bin"))
                    supervisor.parent_check(label_bytes*(3 if louvain_engine=="seurat" else 1),
                                            "Materializing results")
                    break
                except MemoryError:
                    if request["workers"]>1:
                        supervisor.pressure(request["workers"])
                        request["workers"]=max(1,request["workers"]//2)
                        continue
                    if louvain_engine!="simple" or storage!="auto":raise
                    mode="disk"
                    supervisor.pressure(request["workers"])
                    warnings.warn("Restarting Simple with disk-backed result columns.",RuntimeWarning,stacklevel=2)
                    break
        if mode=="disk":
            out,dest=tiled(folder,executable,request,resources,supervisor,work_root,
                           resources["parts"],history)
            if output_dir is None:
                warnings.warn(f"Keep the disk result directory while in use: {dest}",UserWarning,stacklevel=2)
        plan = out["search_plan"]
        if isinstance(plan.get("scan_r_max"),list):
            plan["scan_r_max"] = plan["scan_r_max"][0]
        for counter in ("inherited_stays","inheritance_candidates","root_threshold_stays","root_multicell_stays",
                        "exact_point_runs","right_limit_runs","n_edges"):
            if counter in plan:
                plan[counter] = int(plan[counter])
        settings = dict(graph=graph, louvain_engine=louvain_engine,weight_model="jaccard" if out["k"] else "stored",
                        k_used=out["k"] or None,k_supplied=None if k is None else int(k),
                        vertex_order=names.tolist(), split_points=out["splits"],r_max=out["requested"],
                        effective_r_max=out["limit"],max_clusters="Inf" if max_clusters==math.inf else int(max_clusters),
                        workers=plan["effective_workers"],search_plan=plan,package_version="0.3.1b15",
                        algorithm=request.get("algorithm","SUNLouvainPath-0.1"),diagonal="ignored")
        if louvain_engine=="seurat":
            settings["seurat_control"] = {**{a:request[a] for a in ("algorithm","queries","group")},
                "modularity_fxn":request["fxn"],"n_iter":request["iterations"],"n_start":request["starts"],
                "random_seed":request["seed"],"cluster_name":headers,"verbose":verbose}
            if request["algorithm"]==4:
                settings.update(diagonal="positive unit self-loops in Leiden; ignored in classical Q",
                                effective_seed=max(1,request["seed"]),optimizer_objective="RBConfiguration",
                                optimizer_graph="directed unit arcs on positive SNN entries",scoring_graph="weighted off-diagonal SNN")
                settings["seurat_control"].update(initial_membership=(extra["initial"]+1).tolist(),
                                                 node_sizes=extra["sizes"].tolist())
        else:
            settings["simple_control"] = dict(branch_continuation=True,reuse_moves=True,contraction_inheritance=True)
        projected = None
        if weights=="auto":
            supervisor.parent_check(120*len(types)+96*n,"Reconstructing the projected graph")
            pv = np.asarray(out["projected"],dtype=float)
            scaled = values/out["scale"]
            diag = np.flatnonzero(diagonal>0)
            x,y,ew = edges.row, edges.col, pv[types]
            projected = sparse.csr_matrix((np.r_[ew,ew,np.ones(len(diag))],
                (np.r_[x,y,diag],np.r_[y,x,diag])),shape=(n,n))
            settings["auto_weights"] = dict(k_limit=65536,initial_k_limit=128,k_used=out["k"],
                selection=out["selection"],scale=out["scale"],edge_count=len(types),
                changed_edges=int(np.count_nonzero((values!=pv)[types])),
                diagonal_changed=int(np.sum((diagonal>0)&(diagonal!=1))),
                max_abs_change=float(np.max(abs(values-pv),initial=0)),
                max_scaled_error=float(np.max(abs(scaled-pv),initial=0)))
        settings["storage"]=mode
        if dest is not None:
            settings["disk_directory"]=str(dest)
        result = result_tables(dest or folder,out,names,settings,projected,headers,request)
        settings["memory_plan"]=supervisor.describe({**resources,"storage":mode})
        if dest is not None:
            persist(dest,out,settings,projected)
    if out["limit"]!="Inf":
        warnings.warn(f"MML enumerated the resolution range [0, {out['limit']}].",UserWarning,stacklevel=2)
    if verbose:
        logging.getLogger(__name__).info("MML returned %d eligible partitions",len(result.scores))
    return result

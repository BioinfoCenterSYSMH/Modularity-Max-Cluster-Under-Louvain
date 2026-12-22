"""MML on SciPy matrices and AnnData objects."""
import json
import logging
import math
import os
from pathlib import Path
import subprocess
import tempfile
import warnings
from importlib.metadata import version

import numpy as np
from scipy import sparse

from ._inputs import default_workers, graph_arrays, integer, limit, sequence, seurat_parameters
from .result import result_tables

__version__ = version("mml-clustering")


def enumerate_louvain(data, *, graph=None, cell_names=None, k=None, weights="auto",
                      split_points="auto", r_max=math.inf, workers=None, max_clusters=101,
                      louvain_engine="simple", simple_control=None, seurat_control=None):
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
    names, graph, edges, values, types, diagonal = graph_arrays(data,graph,cell_names)
    n = len(names)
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

    executable = Path(__file__).with_name("mml-worker.exe" if os.name=="nt" else "mml-worker")
    with tempfile.TemporaryDirectory(prefix="mml-") as tmp:
        folder = Path(tmp)
        for key, v in dict(i=edges.row+1,j=edges.col+1,type=types+1,**extra).items():
            np.asarray(v,dtype=np.int32).tofile(folder/(key+".bin"))
        values.astype(np.float64,copy=False).tofile(folder/"weight.bin")
        if request.get("algorithm")==4:
            (diagonal>0).astype(np.int32).tofile(folder/"diagonal.bin")
        (folder/"request.json").write_text(json.dumps(request,allow_nan=False),encoding="utf8")
        child = subprocess.run([str(executable)],cwd=folder,capture_output=True)
        if child.returncode:
            msg = child.stderr.decode("utf8",errors="replace").strip()
            raise ValueError(msg or f"MML worker exited with status {child.returncode}")
        out = json.loads((folder/"result.json").read_bytes())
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
                        workers=plan["effective_workers"],search_plan=plan,package_version=__version__,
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
        result = result_tables(folder,out,names,settings,projected,headers,request)
    if out["limit"]!="Inf":
        warnings.warn(f"MML enumerated the resolution range [0, {out['limit']}].",UserWarning,stacklevel=2)
    if verbose:
        logging.getLogger(__name__).info("MML returned %d eligible partitions",len(result.scores))
    return result

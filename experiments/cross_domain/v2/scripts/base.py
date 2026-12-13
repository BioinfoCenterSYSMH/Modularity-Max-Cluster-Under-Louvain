import os
import sys
from pathlib import Path
from fractions import Fraction as F
from time import perf_counter
from contextlib import contextmanager
import threading
import json
import hashlib
import numpy as np
import pandas as pd
import psutil
from scipy.spatial.distance import pdist, squareform

ROOT = Path(__file__).resolve().parents[1]
REPO = Path(os.environ["MML_SOURCE"]) if "MML_SOURCE" in os.environ else ROOT.parents[2]
V1 = REPO / "experiments/cross_domain"
sys.path.insert(1, str(V1))  # Keep V2 scripts ahead of the V1 plotting module.
import common as old
import mml_native as native

CFG = old.read(ROOT/"configs/design.json")
OUT = Path(os.environ.get("MML_V2_RESULTS", ROOT/"results"))
CACHE = old.CACHE/"v2"/old.file_hash(ROOT/"configs/design.json")[:12]
DATA = V1/"results"
PROC = psutil.Process()
METRICS = ["modularity","silhouette","davies_bouldin","longest"]
HALF = "[0,Inf)"
WINDOW = "[0,6]"
SCOPE = "2-101"
ORDER = "permuted"
for folder in (OUT, CACHE, OUT/"paths", OUT/"queries", OUT/"blind", OUT/"logs"):
    folder.mkdir(exist_ok=True, parents=True)


def save(frame, path):
    path.parent.mkdir(exist_ok=True, parents=True)
    tmp = path.with_suffix(".tmp")
    frame.to_csv(tmp, index=False, lineterminator="\n")
    tmp.replace(path)


def csv(path):
    return pd.read_csv(path, float_precision="round_trip", keep_default_na=False)


def sha(z):
    return old.digest(z, "<i4")


def case_id(case, k, seed=0):
    return f"{case}_k{k}" + (f"_seed{seed}" if seed else "")


def path_dir(key):
    return OUT/"paths"/key


def eligible(g):
    lo, hi = CFG["eligibility"]
    return lo <= g <= hi


def db_score(x, z):
    """Standard mean centroid scatter, pairwise Euclidean centroid distances."""
    counts = np.bincount(z)
    if not 2 <= len(counts) < len(z):
        return None, "invalid cluster count"
    design = old.sparse.csr_matrix((np.ones(len(x)), (z, np.arange(len(x)))), shape=(len(counts),len(x)))
    centers = (design @ x) / counts[:,None]
    residuals = x - centers[z]
    lengths = np.sqrt(np.einsum("ij,ij->i",residuals,residuals))
    scatter = np.bincount(z, weights=lengths)/counts
    between = pdist(centers)
    if np.any(between==0):
        return None, "coincident centroids"
    if not np.any(scatter):
        return None, "zero scatter in every cluster"
    mat = squareform(between)
    np.fill_diagonal(mat, np.inf)
    return float(((scatter[:,None]+scatter)/mat).max(axis=1).mean()), "ok"


def pieces(segments, limit=None):
    """Intersect with the closed window and coalesce connected equal runs."""
    runs = []
    for a,b,lc,rc,p in segments:
        if limit is not None:
            if a > limit or (a == limit and not lc):
                break
            if b is None or b > limit:
                b,rc = limit,True
        if runs and runs[-1][4]==p and runs[-1][1]==a and (lc or runs[-1][3]):
            a,_,lc,_,_ = runs.pop()
        runs.append((a,b,lc,rc,p))
    return runs


def lengths(segments, limit=None):
    result = {}
    for a,b,lc,rc,p in pieces(segments,limit):
        width = np.inf if b is None else b-a
        interval = ("[" if lc else "(")+str(a)+","+("Inf" if b is None else str(b))+("]" if rc else ")")
        result.setdefault(p,[]).append((width,interval))
    return {p:(max(w for w,_ in runs)," | ".join(s for _,s in runs)) for p,runs in result.items()}


def winners(values, metric):
    if not values:
        return []
    best = (min if metric=="davies_bouldin" else max)(values.values())
    return [p for p,v in values.items() if v==best]


def make_graph(case,k,seed=0):
    x,ids,_ = old.features(case)
    graph,nn,stats = old.build_graph(x,ids,k)
    stats["isolated_nodes"]=int(np.sum(np.diff(graph.indptr)==0))
    if k==20:
        reference=old.read(DATA/case/"graph.json")
        for field in ("features_sha256","row_id_sha256","neighbor_positions_sha256","csr_sha256","edges","components"):
            assert stats[field]==reference[field], field
        src=old.CACHE/"intermediates"/case
        if (src/"snn.npz").is_file():
            assert (graph!=old.sparse.load_npz(src/"snn.npz")).nnz==0
            assert np.array_equal(nn,np.load(src/"neighbors.npy"))
    perm = np.arange(len(x))
    if seed:
        perm = np.random.default_rng(seed).permutation(len(x))
        shuffled = graph[perm,:][:,perm].tocsr()
        inv=np.argsort(perm)
        assert (shuffled[inv,:][:,inv]!=graph).nnz==0
        graph = shuffled
    return x,ids,perm,graph,stats


def invoke(graph, ids, k, lo="0", hi="Inf", workers=4):
    out=native.enumerate_louvain(graph,weights="jaccard",k=k,cell_names=list(map(str,ids)),
        max_clusters=None,lower=str(lo),r_max=str(hi),workers=workers,split_points="auto")
    st=out.settings
    assert (st["k"],st["weights"],st["lower"],st["upper"],st["max_clusters"])==(k,"jaccard",str(lo),str(hi),None)
    assert out.partitions.cell.tolist()==list(map(str,ids))
    return out


def point(graph, ids, k, r):
    result=invoke(graph,ids,k,r,r,CFG["point_workers"])
    assert len(result.scores)==1
    seg=result.intervals.iloc[0]
    assert F(seg.lower)==r==F(seg.upper) and seg.lower_closed and seg.upper_closed
    return old.canonical(result.partitions.P1),result.scores.modularity_exact.iloc[0]


@contextmanager
def measure(info):
    stop=threading.Event()
    rss=[PROC.memory_info().rss]
    def poll():
        while not stop.wait(.05):
            rss[0]=max(rss[0],PROC.memory_info().rss)
    thread=threading.Thread(target=poll,daemon=True)
    thread.start()
    start=perf_counter()
    try:
        yield
    finally:
        info.update(wall_s=perf_counter()-start,peak_rss_mib=max(rss[0],PROC.memory_info().rss)/2**20)
        stop.set()
        thread.join()

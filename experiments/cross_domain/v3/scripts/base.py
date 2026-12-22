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
import math
import common as old
import mml_clustering as native
from point import point

if not __debug__:
    raise RuntimeError("Run validation without Python -O")
REPO = ROOT.parents[2]
HOME = Path(os.environ["MML_V3_HOME"]).resolve()
REF = HOME/"reference/lf/experiments/cross_domain"
CFG = old.read(ROOT/"configs/design.json")
OUT = HOME/"run"
CACHE = HOME/"cache"
assert HOME != Path(os.environ["MML_V2_HOME"]).resolve()
assert Path(sys.prefix).resolve()==HOME/"venv"
assert Path(native.__file__).resolve().is_relative_to(HOME/"venv")
assert "mml_native" not in sys.modules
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


def make_graph(case,k,seed=0,*,save_inputs=False):
    x,ids,_ = old.features(case)
    graph,nn,stats = old.build_graph(x,ids,k)
    stats["isolated_nodes"]=int(np.sum(np.diff(graph.indptr)==0))
    # Check only historical input fingerprints. No historical candidates or scores.
    key = case_id(case,k,seed)
    reference = old.read(REF/"v2/results/paths"/key/"manifest.json")["graph"]
    if stats != reference:
        old.dump(OUT/"logs"/(key+"_input_difference.json"),dict(v2=reference,v3=stats))
        raise ValueError(f"Input mismatch for {key}, see logs")
    if save_inputs:
        folder = CACHE/key
        folder.mkdir(exist_ok=True)
        old.sparse.save_npz(folder/"snn.npz",graph)
        np.save(folder/"neighbors.npy",nn)
    perm = np.arange(len(x))
    if seed:
        perm = np.random.default_rng(seed).permutation(len(x))
        shuffled = graph[perm,:][:,perm].tocsr()
        inv=np.argsort(perm)
        assert (shuffled[inv,:][:,inv]!=graph).nnz==0
        graph = shuffled
    return x,ids,perm,graph,stats


def invoke(graph,ids,k,hi="Inf",workers=4):
    names=list(map(str,ids))
    out=native.enumerate_louvain(graph,weights="jaccard",k=k,cell_names=names,
        louvain_engine="simple",max_clusters=math.inf,r_max=hi,workers=workers,split_points="auto")
    st=out.settings
    assert (st["k_used"],st["weight_model"],st["r_max"],st["effective_r_max"],
            st["max_clusters"],st["louvain_engine"])==(k,"jaccard",hi,hi,"Inf","simple")
    assert st["vertex_order"]==out.partitions.cell.tolist()==names
    assert st["package_version"]==native.__version__
    assert int(st["search_plan"]["n_edges"])==old.sparse.triu(graph,k=1).count_nonzero()
    return out


def rss_bytes():
    total=PROC.memory_info().rss
    for child in PROC.children(recursive=True):
        try:
            total+=child.memory_info().rss
        except psutil.NoSuchProcess:
            pass
    return total


@contextmanager
def measure(info):
    stop=threading.Event()
    rss=[rss_bytes()]
    def poll():
        while not stop.wait(.05):
            rss[0]=max(rss[0],rss_bytes())
    thread=threading.Thread(target=poll,daemon=True)
    thread.start()
    start=perf_counter()
    try:
        yield
    finally:
        info.update(wall_s=perf_counter()-start,peak_rss_mib=max(rss[0],rss_bytes())/2**20)
        stop.set()
        thread.join()

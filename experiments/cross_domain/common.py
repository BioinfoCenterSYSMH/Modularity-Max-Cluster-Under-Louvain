"""Shared deterministic data transforms, exact interval geometry and scoring."""
from __future__ import annotations

import hashlib
import json
import os
from fractions import Fraction
from pathlib import Path
from time import perf_counter
from zipfile import ZipFile
import io

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.sparse.csgraph import connected_components
from scipy.spatial.distance import cdist
from sklearn.datasets import load_digits

HERE = Path(__file__).resolve().parent
CACHE = Path(os.environ.get("MML_CACHE", r"F:\MMLProj\.mml-cross-domain"))
RESULT = Path(os.environ.get("MML_RESULTS", HERE / "results"))
CASES = ("digits", "har", "har_stride2")
GRIDS = {"r1": [Fraction(1)], **{
    f"grid_{step}": [Fraction(i, d) for i in range(6*d+1)]
    for step, d in (("1", 1), ("0.1", 10), ("0.01", 100))}}


def dump(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def digest(array, dtype):
    return hashlib.sha256(np.asarray(array, dtype=dtype).tobytes(order="C")).hexdigest()


def file_hash(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def har_file(name, dtype=float):
    # UCI's download wraps the original archive. Read only the requested table.
    outer = CACHE / "uci-har.zip"
    inner = CACHE / "UCI HAR Dataset.zip"
    if not inner.exists():
        with ZipFile(outer) as z:
            inner.write_bytes(z.read(inner.name))
    with ZipFile(inner) as z:
        return np.loadtxt(io.BytesIO(z.read("UCI HAR Dataset/" + name)), dtype=dtype)


def features(case):
    if case == "digits":
        x = load_digits().data / 16
        assert x.shape == (1797, 64)
        return x, np.arange(len(x)), {}
    x = har_file("test/X_test.txt")
    subject = har_file("test/subject_test.txt", int)
    train = har_file("train/subject_train.txt", int)
    assert x.shape == (2947, 561) and len(subject) == len(x) and len(train) == 7352
    assert len(np.unique(train)) == 21 and len(np.unique(subject)) == 9
    assert not np.intersect1d(train, subject).size
    ids = np.arange(len(x))
    if case == "har_stride2":
        ids = np.sort(np.concatenate([ids[subject == s][::2] for s in np.unique(subject)]))
    return x[ids], ids, dict(train_subjects=np.unique(train).tolist(), test_subjects=np.unique(subject).tolist(),
                              retained_by_subject=pd.Series(subject[ids]).value_counts().sort_index().to_dict())


def build_graph(x, ids, k=20):
    n = len(x)
    assert 0 < k < n and len(set(ids)) == n and np.isfinite(x).all()
    # Stable sort scans every candidate, including all ties at the kth boundary.
    order = np.argsort(ids, kind="stable")
    nn = np.empty((n, k), dtype=np.int32)
    ties = 0
    for first in range(0, n, 128):
        rows = np.arange(first, min(first + 128, n))
        d = cdist(x[rows], x, "sqeuclidean")
        d[np.arange(len(rows)), rows] = np.inf
        perm = order[np.argsort(d[:, order], axis=1, kind="stable")]
        nn[rows] = perm[:, :k]
        if n > k + 1:
            ties += np.count_nonzero(d[np.arange(len(rows)), perm[:, k-1]] == d[np.arange(len(rows)), perm[:, k]])
    assert np.all(nn != np.arange(n)[:, None]) and np.all(np.diff(np.sort(nn, axis=1), axis=1) > 0)
    incidence = sparse.csr_matrix((np.ones(n*k, dtype=np.int32), nn.ravel(), np.arange(n+1)*k), shape=(n,n))
    overlap = (incidence @ incidence.T).tocsr()
    assert np.all(overlap.diagonal() == k)
    overlap.setdiag(0)
    overlap.eliminate_zeros()
    overlap.sort_indices()
    assert (overlap != overlap.T).nnz == 0
    t = overlap.data
    assert np.all((t >= 1) & (t <= k))
    graph = overlap.astype(np.float64)
    graph.data = t / (2*k-t)
    assert not graph.diagonal().any() and (graph != graph.T).nnz == 0
    assert np.array_equal(t, np.rint(2*k*graph.data/(1+graph.data)))
    components, labels = connected_components(graph, directed=False)
    h = hashlib.sha256()
    for a, typ in ((np.array(graph.shape), "<i8"), (graph.indptr, "<i8"), (graph.indices, "<i4"), (graph.data, "<f8")):
        h.update(np.asarray(a, dtype=typ).tobytes())
    stats = dict(n=n, dimensions=x.shape[1], k=k, edges=graph.nnz//2, components=components,
                 component_sizes=np.bincount(labels).tolist(), boundary_tie_rows=int(ties),
                 weight_histogram_edges={str(v):int(c//2) for v,c in zip(*np.unique(t, return_counts=True))},
                 row_id_sha256=digest(ids, "<i8"), features_sha256=digest(x, "<f8"),
                 neighbor_positions_sha256=digest(nn, "<i4"), csr_sha256=h.hexdigest())
    return graph, nn, stats


def canonical(labels):
    _, first, inv = np.unique(labels, return_index=True, return_inverse=True)
    rank = np.empty(len(first), dtype="<i4")
    rank[np.argsort(first)] = np.arange(len(first))
    return rank[inv]


def silhouette(distances, focal, labels):
    # distances has shape [all observations, focal observations], in C order.
    n = len(labels)
    counts = np.bincount(labels)
    g = len(counts)
    if g < 2 or g == n:
        return np.nan
    membership = sparse.csr_matrix((np.ones(n), (labels, np.arange(n))), shape=(g, n))
    sums = membership @ distances
    own = labels[focal]
    j = np.arange(len(focal))
    a = sums[own, j] / np.maximum(1, counts[own]-1)
    sums /= counts[:, None]
    sums[own, j] = np.inf
    b = sums.min(axis=0)
    denom = np.maximum(a,b)
    s = np.divide(b-a, denom, out=np.zeros_like(a), where=denom>0)
    s[counts[own] == 1] = 0
    return float(s.mean())


def scoring_plan(x):
    n = len(x)
    d = cdist(x,x, "euclidean")
    ids = np.arange(n)
    pilots = []
    for g in (8, max(2, n//10), max(2, n//2)):
        t = perf_counter()
        silhouette(d, ids, ids % g)
        pilots.append(perf_counter()-t)
    forecast = float(np.median(pilots))*5*n
    focal = ids if forecast <= 300 else np.sort(np.random.default_rng(20261209).choice(n, 256, replace=False))
    return np.ascontiguousarray(d[:, focal]), focal, dict(mode="exact" if len(focal)==n else "estimated",
        pilot_seconds=pilots, projected_seconds=forecast, focal_n=len(focal), pilot_candidate_count=5*n)


def parse_intervals(frame):
    segments = [(Fraction(r.lower), None if r.upper == "Inf" else Fraction(r.upper),
                 bool(r.lower_closed), bool(r.upper_closed), r.partition) for r in frame.itertuples()]
    assert segments[0][0] == 0 and segments[0][2] and segments[-1][1] is None
    for a,b,lc,rc,_ in segments:
        assert b is None or a < b or (a==b and lc and rc)
    for left,right in zip(segments,segments[1:]):
        assert left[1] == right[0] and left[3] != right[2]
    return segments


def contains(seg, x):
    a,b,lc,rc,_ = seg
    return (a<x or (lc and a==x)) and (b is None or x<b or (rc and x==b))


def query_grid(segments, points):
    pos = 0
    result = []
    for x in points:
        while pos < len(segments) and not contains(segments[pos], x):
            pos += 1
        assert pos < len(segments), f"uncovered grid point {x}"
        result.append(segments[pos][-1])
    return result


def reachable(segments, limit=Fraction(6)):
    return {name for lo,hi,lc,rc,name in segments if lo < limit or (lo == limit and lc)}

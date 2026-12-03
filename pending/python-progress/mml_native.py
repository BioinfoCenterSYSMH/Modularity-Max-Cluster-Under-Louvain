"""Direct, in-process Python binding for the frozen MML 9044 Simple kernel."""
from __future__ import annotations

import ctypes as ct
import math
import operator
import os
from concurrent.futures import ThreadPoolExecutor, TimeoutError
from dataclasses import dataclass
from pathlib import Path
from time import perf_counter

import numpy as np
import pandas as pd
from progress_ui import _active


@dataclass
class MMLResult:
    partitions: pd.DataFrame
    intervals: pd.DataFrame
    scores: pd.DataFrame
    recommendation: pd.DataFrame
    settings: dict


P, I, S, D, Z = ct.c_void_p, ct.c_int, ct.c_char_p, ct.c_double, ct.c_size_t


class _Times(ct.Structure):
    _fields_ = [(field, D) for field in ("graph", "plan", "initial", "enumerate", "score")]


class _Segment(ct.Structure):
    _fields_ = [("lower", S), ("upper", S), ("id", I), ("lower_closed", I), ("upper_closed", I)]


class _Score(ct.Structure):
    _fields_ = [("exact", S), ("value", D), ("best", I)]


class _Rec(ct.Structure):
    _fields_ = [("status", S), ("minimum", S), ("infimum", S), ("witness", S),
                ("approximate", D), ("id", I), ("witness_id", I)]


def _load():
    path = Path(__file__).with_name("mml9044.dll" if os.name == "nt" else "libmml9044.so")
    lib = ct.CDLL(str(path))
    functions = {
        "scan": (P, [I, P, P, P, Z, P, P, Z, I, S, S, ct.POINTER(S), Z, I, I, P]),
        "free": (None, [P]), "n_parts": (Z, [P]), "n_segments": (Z, [P]),
        "workers": (I, [P]), "times": (_Times, [P]), "n_cuts": (Z, [P]), "cut": (S, [P, Z]),
        "segment": (_Segment, [P, Z]), "score": (_Score, [P, Z]),
        "recommendation": (_Rec, [P]), "copy_membership": (I, [P, P, P, Z, Z]),
        "token_new": (P, []), "token_stop": (None, [P]), "token_free": (None, [P]),
        "error": (S, []), "version": (S, []), "watch": (None,[P]),
        "sample": (None,[P,ct.POINTER(ct.c_uint64)]),
    }
    for name, (restype, argtypes) in functions.items():
        fn = getattr(lib, "mml_" + name)
        fn.restype = restype
        fn.argtypes = argtypes
    return lib


_lib = _load()
_MAX = np.iinfo(np.int32).max


def _int(value, name, minimum=0):
    if isinstance(value, (bool, np.bool_)):
        raise TypeError(f"{name} must be an integer")
    value = operator.index(value)
    if not minimum <= value <= _MAX:
        raise ValueError(f"{name} must be between {minimum} and {_MAX}")
    return value


def _codes(x, name):
    a = np.asarray(x)
    if a.ndim != 1 or a.size and a.dtype.kind not in "iu":
        raise ValueError(f"{name} must be a one-dimensional integer array")
    if a.dtype != np.int32 and a.size and (int(a.min()) < 1 or int(a.max()) > _MAX):
        raise ValueError(f"{name} has a value outside the positive int32 range")
    return np.require(a, dtype=np.int32, requirements=["C", "A"])


def _reals(x, name):
    a = np.asarray(x)
    if a.ndim != 1 or a.size and a.dtype.kind not in "iuf":
        raise ValueError(f"{name} must be a one-dimensional numeric array")
    return np.require(a, dtype=np.float64, requirements=["C", "A"])


def _number_text(x, allow_inf=False):
    text = str(x)
    if "\0" in text:
        raise ValueError("Resolution text contains a null byte")
    if allow_inf and text.lower() in {"inf", "infinity", "+inf", "+infinity"}:
        return b"Inf"
    return text.encode("ascii")


def _invoke(args, token):
    # mml_error belongs to the thread that called the C++ library.
    def call():
        handle = _lib.mml_scan(*args, token)
        if not handle:
            raise ValueError(_lib.mml_error().decode("utf8", "replace"))
        return handle

    report=_active.get()
    if report is not None:_lib.mml_watch(token)
    with ThreadPoolExecutor(max_workers=1, thread_name_prefix="mml-native") as pool:
        future = pool.submit(call)
        try:
            while True:
                try:
                    return future.result(timeout=0.15)
                except TimeoutError:
                    if report is not None:report.native(_lib,ct,token)
                    continue
        except KeyboardInterrupt:
            _lib.mml_token_stop(token)
            try:
                discarded = future.result()
            except ValueError:
                pass
            else:
                _lib.mml_free(discarded)
            raise


def _text(x):
    return None if x is None else x.decode("ascii")


def _partition(i):
    return f"P{i}" if i > 0 else None


def _r_numbers(values):
    # R's NA_real_ is a specific IEEE 754 NaN. Preserve the payload for
    # binary interchange when Q or the recommended minimum is undefined.
    a = np.asarray(values, dtype=np.float64).copy()
    a.view(np.uint64)[np.isnan(a)] = 0x7ff00000000007a2
    return a


def enumerate_encoded(n, i, j, types, values, overlap, k, *, cell_names=None, lower="0", upper="Inf",
                      workers=1, max_clusters=None, split_points="auto"):
    """Enumerate exact Simple Louvain paths for one upper triangle, using 1-based codes.

    k>0 uses exact overlap/(2*k-overlap) weights. k=0 uses the exact binary
    representation of each supplied positive weight. Absent cluster caps mean
    unrestricted enumeration. Positive lower bounds use the native serial
    closed-window entry point, with unlimited groups and automatic cuts.
    """
    started = perf_counter()
    n, k, workers = _int(n, "n", 1), _int(k, "k"), _int(workers, "workers", 1)
    cap = 0 if max_clusters is None or max_clusters == math.inf else _int(max_clusters, "max_clusters", 1)
    i, j, types = _codes(i, "i"), _codes(j, "j"), _codes(types, "types")
    values = _reals(values, "values")
    overlap = _reals([] if overlap is None else overlap, "overlap")
    if len(i) != len(j) or len(i) != len(types):
        raise ValueError("i, j and types must have equal lengths")
    if k:
        if len(values) != len(overlap):
            raise ValueError("values and overlap must have equal lengths for Jaccard weights")
        if not np.all((overlap >= 1) & (overlap <= k) & (np.floor(overlap) == overlap)):
            raise ValueError("Jaccard overlap codes must be integers in [1,k]")
        if not np.array_equal(values, overlap / (2 * k - overlap)):
            raise ValueError("Weights do not match the supplied exact Jaccard overlap codes")
    names = list(cell_names) if cell_names is not None else [str(x) for x in range(n)]
    if len(names) != n or any(not isinstance(s, str) for s in names) or len(set(names)) != n:
        raise ValueError("cell_names must be n distinct strings in the original order")
    low, high = _number_text(lower), _number_text(upper, True)
    if isinstance(split_points, str):
        cut_values = [b"auto"] if split_points == "auto" else [_number_text(split_points)]
    else:
        cut_values = [_number_text(x) for x in split_points]
    cuts = (S * len(cut_values))(*cut_values)
    args = (n, i.ctypes.data, j.ctypes.data, types.ctypes.data, len(i), values.ctypes.data,
            overlap.ctypes.data, len(values), k, low, high, cuts, len(cuts), workers, cap)
    token = _lib.mml_token_new()
    if not token:
        raise MemoryError("Unable to allocate a cancellation token")
    handle = None
    try:
        input_done = perf_counter()
        handle = _invoke(args, token)
        report=_active.get()
        if report is not None:
            report.native(_lib,ct,token)
            report.send("building_tables")
        native_done = perf_counter()
        count = _lib.mml_n_parts(handle)
        matrix = np.empty((n, count), dtype=np.int32, order="F")
        counts = np.empty(count, dtype=np.int32)
        if not _lib.mml_copy_membership(handle, matrix.ctypes.data, counts.ctypes.data, n, count):
            raise RuntimeError("Native membership shape differs from result dimensions")
        ids = [f"P{p+1}" for p in range(count)]
        segments = []
        for idx in range(_lib.mml_n_segments(handle)):
            s = _lib.mml_segment(handle, idx)
            segments.append((ids[s.id-1], _text(s.lower), _text(s.upper), bool(s.lower_closed),
                             bool(s.upper_closed), int(counts[s.id-1])))
        scores = []
        for idx, label in enumerate(ids):
            s = _lib.mml_score(handle, idx)
            scores.append((label, int(counts[idx]), s.value, _text(s.exact), None if s.best < 0 else bool(s.best)))
        r = _lib.mml_recommendation(handle)
        recommendation = dict(status=_text(r.status), recommended_resolution=_text(r.minimum),
                              recommended_resolution_numeric=r.approximate, partition=_partition(r.id),
                              infimum=_text(r.infimum), representative_resolution=_text(r.witness),
                              representative_partition=_partition(r.witness_id))
        cpu_times = _lib.mml_times(handle)
        used = _lib.mml_workers(handle)
        splits = [_text(_lib.mml_cut(handle, x)) for x in range(_lib.mml_n_cuts(handle))]
    finally:
        if handle:
            _lib.mml_free(handle)
        _lib.mml_token_free(token)
    transfer_done = perf_counter()
    partitions = pd.DataFrame(matrix, index=names, columns=ids, copy=False)
    partitions.insert(0, "cell", names)
    intervals = pd.DataFrame(segments, columns=["partition","lower","upper","lower_closed","upper_closed","n_clusters"])
    scores = pd.DataFrame(scores, columns=["partition","n_clusters","modularity","modularity_exact","is_max"])
    recommendation = pd.DataFrame([recommendation])
    scores["modularity"] = _r_numbers(scores["modularity"])
    recommendation["recommended_resolution_numeric"] = _r_numbers(recommendation["recommended_resolution_numeric"])
    finished = perf_counter()
    timings = dict(input_seconds=input_done-started, native_seconds=native_done-input_done,
                   graph_seconds=cpu_times.graph, plan_seconds=cpu_times.plan,
                   initial_seconds=cpu_times.initial, enumeration_seconds=cpu_times.enumerate,
                   score_seconds=cpu_times.score, output_transfer_seconds=transfer_done-native_done,
                   dataframe_seconds=finished-transfer_done, total_seconds=finished-started)
    settings = dict(engine=_lib.mml_version().decode(), weights="jaccard" if k else "stored", k=k,
                    lower=low.decode(), upper=high.decode(), max_clusters=cap or None,
                    workers_requested=workers, workers_used=used, split_points=splits, timings=timings)
    return MMLResult(partitions, intervals, scores, recommendation, settings)


def enumerate_louvain(data, *, k=None, weights="jaccard", graph=None, cell_names=None, lower="0",
                      r_max="Inf", workers=1, max_clusters=101, split_points="auto"):
    """Simple Louvain for a symmetric SNN matrix or AnnData.obsp entry.

    Supply the construction k for strict Jaccard. Use weights='stored' and
    omit k to retain input binary64 weights. Diagonal entries are ignored.
    """
    from scipy import sparse

    start = perf_counter()
    if hasattr(data, "obsp") and hasattr(data, "obs_names"):
        if cell_names is not None:
            raise ValueError("The AnnData object already supplies cell names")
        options = [key for key in data.obsp if key.lower().endswith("snn")]
        if graph is None:
            graph = "RNA_snn" if "RNA_snn" in options else (options[0] if len(options) == 1 else None)
        if graph is None:
            raise ValueError("Specify the SNN matrix key in adata.obsp using graph=")
        cell_names = list(map(str, data.obs_names))
        data = data.obsp[graph]
    elif graph is not None:
        raise ValueError("graph= selects a matrix inside an AnnData object")
    if np.iscomplexobj(data):
        raise ValueError("SNN weights must be real")
    matrix = sparse.csc_matrix(data, dtype=np.float64, copy=True)
    n = _int(matrix.shape[0], "n", 1)
    if matrix.shape[1] != n:
        raise ValueError("The SNN matrix must be square")
    if not np.isfinite(matrix.data).all() or np.any(matrix.data < 0):
        raise ValueError("SNN weights must be finite and nonnegative")
    matrix.sum_duplicates()
    matrix.eliminate_zeros()
    if not np.isfinite(matrix.data).all() or (matrix != matrix.T).nnz:
        raise ValueError("The SNN matrix must be finite and symmetric")
    tri = sparse.triu(matrix, k=1, format="csc")
    tri.sort_indices()
    vals, types = np.unique(tri.data, return_inverse=True)
    if weights == "jaccard" and k is not None:
        k = _int(k, "k", 1)
        if np.any(vals > 1):
            raise ValueError("Jaccard weights must lie in [0,1]")
        shared = np.rint(2*k*vals/(1+vals))
    elif weights == "stored" and k is None:
        k, shared = 0, None
    else:
        raise ValueError("Supply k for weights='jaccard', or omit k for weights='stored'")
    rows = tri.indices.astype(np.int32, copy=False) + 1
    columns = np.repeat(np.arange(1,n+1,dtype=np.int32),np.diff(tri.indptr))
    if len(vals) > _MAX:
        raise ValueError("Too many distinct edge weights for the native type index")
    codes = types.astype(np.int32, copy=False) + 1
    del matrix, tri, types
    prepared = perf_counter()
    result = enumerate_encoded(n, rows, columns, codes, vals, shared, k,
                               cell_names=cell_names, lower=lower, upper=r_max, workers=workers,
                               max_clusters=max_clusters, split_points=split_points)
    result.settings.update(graph=graph, graph_prepare_seconds=prepared-start,
                           end_to_end_seconds=perf_counter()-start)
    return result

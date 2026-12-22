"""Independent, serial Simple Louvain queries on the closed singleton [r,r].

The worker retains the encoded graph input only. The sampler sees the queried
membership and exact Q and has no access to intervals outside the query.
"""
import atexit
from fractions import Fraction
import hashlib
import json
import os
from pathlib import Path
import subprocess
import threading

import numpy as np
from scipy import sparse
from mml_clustering._inputs import graph_arrays, integer


REPO = Path(__file__).resolve().parents[4]
HOME = Path(os.environ.get("MML_V3_HOME", REPO.parent / ".mml-regression-v3"))
BINARY = HOME / "build" / "mml-point.exe"
_lock = threading.Lock()
_worker = _key = None


def _verify_build():
    build = json.loads(BINARY.with_name("point_build.json").read_text(encoding="utf-8-sig"))
    sources = [(REPO / "python/native" / name, h) for name, h in build["native_sha256"].items()]
    sources += [(Path(__file__).with_suffix(".cpp"), build["adapter_sha256"]),
                (BINARY, build["sha256"])]
    for path, expected in sources:
        if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise RuntimeError(f"Rebuild the point worker after changes to {path}")


def _fingerprint(graph):
    h = hashlib.sha256()
    for a in (graph.indptr, graph.indices, graph.data):
        h.update(f"{a.shape} {a.dtype}".encode())
        h.update(np.ascontiguousarray(a))
    return graph.shape, h.digest()


def _close():
    global _worker, _key
    p, _worker, _key = _worker, None, None
    if p is not None:
        try:
            p.stdin.close()
        except BrokenPipeError:
            pass
        try:
            p.wait(timeout=5)
        except subprocess.TimeoutExpired:
            p.kill()
            p.wait()
        p.stdout.close()
        p.stderr.close()


atexit.register(_close)


def _start(graph, ids, k, key):
    global _worker, _key
    _close()
    _verify_build()
    names, _, edges, values, types, _ = graph_arrays(graph, None, ids)
    args = [str(BINARY), str(len(names)), str(k), str(edges.nnz), str(len(values))]
    _worker = subprocess.Popen(args, stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                               stderr=subprocess.PIPE)
    for a in (edges.row, edges.col, types):
        _worker.stdin.write(np.asarray(a + 1, dtype="<i4").tobytes())
    _worker.stdin.write(np.asarray(values, dtype="<f8").tobytes())
    _key = key


def point(graph, ids, k, r):
    """Return canonical int32 memberships and exact Q for a nonempty Jaccard graph."""
    r = str(Fraction(r))
    k = integer(k, "k")
    names = tuple(map(str, ids))
    graph = sparse.csr_matrix(graph, copy=False)
    key = (_fingerprint(graph), names, k)
    with _lock:
        try:
            if _key != key:
                _start(graph, names, k, key)
            _worker.stdin.write((r + "\n").encode("ascii"))
            _worker.stdin.flush()
            reply = _worker.stdout.readline()
            if not reply:
                raise RuntimeError(_worker.stderr.read().decode(errors="replace") or "Point worker exited")
            observed, q, body = reply.decode("ascii").split(maxsplit=2)
            labels = np.fromstring(body, dtype="<i4", sep=" ")
            if observed != r or len(labels) != len(names):
                raise RuntimeError("Unexpected point worker reply")
            _, first, inv = np.unique(labels, return_index=True, return_inverse=True)
            rank = np.empty(len(first), dtype="<i4")
            rank[np.argsort(first)] = np.arange(len(first))
            return rank[inv.ravel()], q
        except BaseException:
            _close()
            raise

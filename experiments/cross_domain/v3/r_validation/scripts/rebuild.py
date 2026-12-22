"""Optional fresh Python reference. No historical experiment files are opened."""
from __future__ import annotations

from fractions import Fraction
import hashlib
from importlib.metadata import distribution
import json
import math
import os
from pathlib import Path
from time import perf_counter

import numpy as np
import pandas as pd
from scipy import sparse

from graphs import _check, _csr_hash, _hash


def _digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def _read_graph(folder):
    spec = json.loads((folder / "expected.json").read_text(encoding="utf-8"))
    ids = (folder / "ids.txt").read_text(encoding="ascii").splitlines()
    n, k = len(ids), int((folder / "k.txt").read_text(encoding="ascii"))
    _check((n, k) == (spec["n"], spec["k"]) and len(set(ids)) == n, "Graph dimensions or IDs differ")
    _check(_hash(np.asarray(ids, dtype="<i8").tobytes()) == spec["row_id_sha256"], "Unexpected ID order")
    raw = (folder / "edges.bin").read_bytes()
    _check(_hash(raw) == spec["edges_sha256"], "Unexpected edge stream")
    i, j, t = np.frombuffer(raw, dtype="<i4").reshape(spec["edges"], 3).T
    _check(np.all((0 <= i) & (i < j) & (j < n) & (t > 0) & (t <= k)), "Invalid overlap graph")
    upper = sparse.csr_matrix((t / (2*k - t), (i, j)), shape=(n, n))
    graph = (upper + upper.T).tocsr()
    graph.sort_indices()
    _check(_csr_hash(graph) == spec["csr_sha256"], "Reconstructed Python graph differs from exported graph")
    return graph, ids, spec


def _validate_intervals(frame, upper):
    last, closed = Fraction(0), False
    for row in frame.itertuples():
        left = Fraction(row.lower)
        right = None if row.upper == "Inf" else Fraction(row.upper)
        _check(last == left and closed != row.lower_closed, "Missing or multiply owned boundary")
        _check(right is None or left < right or left == right and row.lower_closed and row.upper_closed,
               "Invalid resolution interval")
        last, closed = right, row.upper_closed
    _check((last, closed) == ((None, False) if upper == "Inf" else (Fraction(upper), True)),
           "Unexpected upper endpoint")


def rebuild(folder: Path, destination: Path, domain: str, workers: int) -> dict:
    """Enumerate a fresh uncapped path via mml-clustering, with no V3 cache dependency."""
    import mml_clustering as mml

    folder, destination = Path(folder), Path(destination)
    _check(domain in ("halfline", "window"), f"Unknown resolution domain {domain!r}")
    _check(not destination.exists() or not any(destination.iterdir()), "Use an empty destination")
    dist = distribution("mml-clustering")
    module = Path(mml.__file__).resolve()
    _check(dist.version == mml.__version__ == "0.3.1b13", "Reference requires mml-clustering 0.3.1b13")
    _check(module == Path(dist.locate_file("mml_clustering/__init__.py")).resolve(),
           "Python module does not belong to the installed distribution")
    binary = module.with_name("mml-worker.exe" if os.name == "nt" else "mml-worker")
    worker_hash = _digest(binary)
    graph, ids, spec = _read_graph(folder)
    upper = "Inf" if domain == "halfline" else "6"
    start = perf_counter()
    result = mml.enumerate_louvain(graph, cell_names=ids, k=spec["k"], weights="jaccard",
                                  louvain_engine="simple", split_points="auto", max_clusters=math.inf,
                                  r_max=upper, workers=workers)
    elapsed = perf_counter() - start
    settings = result.settings
    expected = dict(louvain_engine="simple", weight_model="jaccard", max_clusters="Inf", k_used=spec["k"],
                    vertex_order=ids, r_max=upper, effective_r_max=upper, package_version=dist.version)
    for name, value in expected.items():
        _check(settings[name] == value, f"Unexpected Python setting {name}")
    _check(settings["search_plan"]["n_edges"] == spec["edges"], "Python graph edge count changed")
    _check(result.partitions.cell.tolist() == ids, "Python worker changed the vertex order")
    _validate_intervals(result.intervals, upper)
    frame = result.scores.copy()
    _check(frame.partition.is_unique and set(frame.partition) == set(result.intervals.partition),
           "Incomplete Python partition roster")
    members = np.empty((len(frame), len(ids)), dtype="<i4")
    hashes = []
    for pos, row in enumerate(frame.itertuples()):
        Fraction(row.modularity_exact)
        z, levels = pd.factorize(result.partitions[row.partition], sort=False)
        _check(len(levels) == row.n_clusters and z.min() == 0, "Invalid membership vector")
        members[pos] = z
        hashes.append(_hash(members[pos].tobytes()))
    _check(len(set(hashes)) == len(hashes), "Duplicate canonical memberships")
    frame["sha256"] = hashes
    frame["matrix_row"] = np.arange(len(frame))
    destination.mkdir(exist_ok=True, parents=True)
    with (destination / "members.npy").open("xb") as stream:
        np.save(stream, members, allow_pickle=False)
    frame.to_csv(destination / "candidates.csv", index=False, mode="x", lineterminator="\n")
    result.intervals.to_csv(destination / "intervals.csv", index=False, mode="x", lineterminator="\n")
    return dict(key=spec["key"], domain=domain, package="mml-clustering", version=dist.version,
                module=str(module), binary=str(binary), native_sha256=worker_hash,
                native_algorithm=settings["algorithm"], louvain_engine=settings["louvain_engine"],
                weight_model=settings["weight_model"], k=spec["k"], max_clusters=settings["max_clusters"],
                r_max=upper, workers=int(settings["workers"]), wall_s=elapsed, csr_sha256=spec["csr_sha256"],
                unique=len(frame), intervals=len(result.intervals), matrix_sha256=_digest(destination / "members.npy"),
                candidates_sha256=_digest(destination / "candidates.csv"),
                intervals_sha256=_digest(destination / "intervals.csv"))

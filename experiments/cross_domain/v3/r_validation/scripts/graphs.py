"""Rebuild V3 inputs and verify the actual CSC slots returned by Seurat.

The interchange format is a lexicographically sorted stream of little-endian
int32 (i, j, t) triples, i < j. t is the integer shared-neighbour count.
No partition, path, selection or evaluation output is used here.
"""
from __future__ import annotations

import csv
import hashlib
import importlib.util
import io
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.request import urlopen
from zipfile import ZipFile

import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import connected_components
import sklearn

V3 = Path(__file__).resolve().parents[2]
HAR_URL = ("https://archive.ics.uci.edu/static/public/240/"
           "human+activity+recognition+using+smartphones.zip")
INNER = "UCI HAR Dataset.zip"


def _check(ok, message):
    if not ok:
        raise ValueError(message)


def _hash(data):
    return hashlib.sha256(data).hexdigest()


def _csr_hash(graph):
    h = hashlib.sha256()
    for data, dtype in ((graph.shape, "<i8"), (graph.indptr, "<i8"),
                        (graph.indices, "<i4"), (graph.data, "<f8")):
        h.update(np.asarray(data, dtype=dtype).tobytes())
    return h.hexdigest()


def _common(work, identity):
    """Load just the pinned transformation code, without importing V3 base.py."""
    path = V3 / "scripts/common.py"
    _check(_hash(path.read_bytes()) == identity["code"]["common.py"], "Unexpected V3 common.py")
    spec = importlib.util.spec_from_file_location("_v3_input_transforms", path)
    module = importlib.util.module_from_spec(spec)
    previous = os.environ.get("MML_V3_HOME")
    try:
        os.environ["MML_V3_HOME"] = str(work)
        spec.loader.exec_module(module)
    finally:
        if previous is None:
            os.environ.pop("MML_V3_HOME", None)
        else:
            os.environ["MML_V3_HOME"] = previous
    return module


def _har(har_zip, work, hashes):
    if har_zip is not None:
        raw = Path(har_zip).read_bytes()
    else:
        with urlopen(HAR_URL, timeout=120) as response:
            raw = response.read()
    digest = _hash(raw)
    if digest == hashes["uci-har.zip"]:
        with ZipFile(io.BytesIO(raw)) as archive:
            raw = archive.read(INNER)
    _check(_hash(raw) == hashes[INNER], "UCI HAR archive SHA-256 mismatch")
    with ZipFile(io.BytesIO(raw)) as archive:
        for name in ("test/X_test.txt", "test/subject_test.txt", "train/subject_train.txt"):
            _check(_hash(archive.read("UCI HAR Dataset/" + name)) == hashes[name], name + " SHA-256 mismatch")
    (work / "data").mkdir()
    (work / "data" / INNER).write_bytes(raw)
    return {"raw_sha256": digest, "har_inner_sha256": _hash(raw)}


def _fingerprints(key, stats, manifest):
    path = V3 / "results/input_comparison.csv"
    _check(_hash(path.read_bytes()) == manifest["science_outputs_sha256"][path.name],
           "Unexpected V3 input fingerprint table")
    with path.open(encoding="utf-8", newline="") as stream:
        ref, = [r for r in csv.DictReader(stream) if r["key"] == key]
    for field in ("n", "dimensions", "k", "edges", "boundary_tie_rows", "features_sha256",
                  "row_id_sha256", "neighbor_positions_sha256", "csr_sha256"):
        _check(str(stats[field]) == ref["v3_" + field], f"V3 {key} {field} differs")
    _check(stats == manifest["paths"][key]["graph"], f"V3 {key} graph metadata differs")


def _overlaps(nn):
    n, k = nn.shape
    incidence = sparse.coo_matrix((np.ones(n*k, dtype="<i4"),
                                   (np.repeat(np.arange(n), k), nn.ravel())), shape=(n, n)).tocsr()
    overlap = (incidence @ incidence.T).tocsr()
    overlap.setdiag(0)
    overlap.eliminate_zeros()
    overlap.sort_indices()
    return overlap


def _write(path, data):
    if path.exists():
        _check(path.read_bytes() == data, f"Existing input differs at {path}. Choose a new directory.")
    else:
        with path.open("xb") as stream:
            stream.write(data)


def prepare(key: str, folder: Path, v3_home: Path | None = None, har_zip: Path | None = None) -> dict:
    """Rebuild, authenticate, and optionally require elementwise V3 cache equality."""
    _check(__debug__, "V3 transform assertions must be enabled")
    _check(key in ("digits_k20", "har_k20", "smoke"), f"Unsupported input {key!r}")
    folder = Path(folder)
    folder.mkdir(exist_ok=True, parents=True)
    manifest = json.loads((V3 / "results/run_manifest.json").read_text(encoding="utf-8"))
    identity = manifest["identity"]
    hashes = identity["inputs"]
    raw = {}
    k = 2 if key == "smoke" else 20
    with TemporaryDirectory(dir=folder) as work:
        common = _common(Path(work), identity)
        if key == "smoke":
            # Each point's nearest neighbours are the two other points of its triple.
            ids = np.arange(105)
            x = (10 * (ids // 3) + ids % 3).astype(float)[:, None]
        else:
            if key == "digits_k20":
                file = Path(sklearn.__file__).parent / "datasets/data/digits.csv.gz"
                raw["raw_sha256"] = _hash(file.read_bytes())
                _check(raw["raw_sha256"] == hashes[file.name], "Digits SHA-256 mismatch")
            else:
                if har_zip is None and v3_home is not None:
                    har_zip = Path(v3_home) / "data/uci-har.zip"
                raw = _har(har_zip, Path(work), hashes)
            x, ids, _ = common.features(key.split("_")[0])
        graph, nn, stats = common.build_graph(x, ids, k)
    stats["isolated_nodes"] = int(np.sum(np.diff(graph.indptr) == 0))
    if key == "smoke":
        _check(stats["components"] == 35 and stats["component_sizes"] == [3]*35, "Smoke topology")
        source = "synthetic"
    else:
        _fingerprints(key, stats, manifest)
        source = "raw rebuild"
        if v3_home is not None:
            cache = Path(v3_home) / "cache" / key
            for name in ("neighbors.npy", "snn.npz"):
                digest = _hash((cache / name).read_bytes())
                _check(digest == manifest["paths"][key]["cache_files"][name], f"V3 {name} SHA-256 mismatch")
                raw["cache_" + name.split(".")[0] + "_sha256"] = digest
            cached = sparse.load_npz(cache / "snn.npz")
            _check(np.array_equal(nn, np.load(cache / "neighbors.npy", allow_pickle=False)), "V3 neighbour mismatch")
            _check(cached.format == "csr" and cached.shape == graph.shape and
                   all(np.array_equal(getattr(graph, a), getattr(cached, a)) for a in ("indptr", "indices", "data")),
                   "V3 cached CSR mismatch")
            graph = cached
            source = "V3 cache verified against raw rebuild"

    shared = _overlaps(nn)
    t = shared.data
    _check(np.array_equal(shared.indptr, graph.indptr) and np.array_equal(shared.indices, graph.indices)
           and np.array_equal(t / (2*k-t), graph.data), "Overlap counts do not reconstruct graph")
    upper = sparse.triu(shared, k=1, format="csr")
    upper.sort_indices()
    edges = np.column_stack((np.repeat(np.arange(len(ids)), np.diff(upper.indptr)),
                             upper.indices, upper.data)).astype("<i4").tobytes()
    result = dict(key=key, input_source=source, edges_sha256=_hash(edges), **raw)
    result.update({name: str(value) if isinstance(value, str) else int(value)
                   for name, value in stats.items() if name not in ("component_sizes", "weight_histogram_edges")})
    _write(folder / "edges.bin", edges)
    _write(folder / "ids.txt", "".join(f"{i}\n" for i in ids).encode("ascii"))
    _write(folder / "k.txt", f"{k}\n".encode("ascii"))
    _write(folder / "expected.json", (json.dumps(result, indent=2, sort_keys=True) + "\n").encode())
    return result


def verify(folder: Path, returned: Path) -> dict:
    """Compare actual 0-based R CSC slots to the symmetric graph, including every bit of x."""
    folder, returned = Path(folder), Path(returned)
    spec = json.loads((folder / "expected.json").read_text(encoding="utf-8"))
    n, k, m = spec["n"], spec["k"], spec["edges"]
    ids = (returned / "ids.txt").read_text(encoding="utf-8-sig").splitlines()
    _check(ids == (folder / "ids.txt").read_text(encoding="ascii").splitlines() and len(ids) == n,
           "R vertex order or ID mismatch")
    id_hash = _hash(np.asarray(ids, dtype="<i8").tobytes())
    _check(id_hash == spec["row_id_sha256"], "Unexpected vertex ID hash")
    raw = (folder / "edges.bin").read_bytes()
    _check(_hash(raw) == spec["edges_sha256"] and int((folder / "k.txt").read_text()) == k,
           "Graph inputs changed during the R run")
    a, b, t = np.frombuffer(raw, dtype="<i4").reshape(m, 3).T
    _check(np.all((0 <= a) & (a < b) & (b < n) & (t > 0) & (t <= k)), "Invalid shared counts")
    upper = sparse.csc_matrix((t, (a, b)), shape=(n, n))
    counts = (upper + upper.T).tocsc()
    counts.sort_indices()

    def slot(name, dtype):
        return np.frombuffer((returned / (name + ".bin")).read_bytes(), dtype=dtype)

    i, p, x = slot("i", "<i4"), slot("p", "<i4"), slot("x", "<f8")
    _check(len(i) == len(x) == 2*m and np.array_equal(p, counts.indptr)
           and np.array_equal(i, counts.indices), "R CSC structure mismatch")
    _check(np.isfinite(x).all() and np.all((0 < x) & (x <= 1)), "Invalid R edge weight")
    _check(np.array_equal(np.rint(2*k*x/(1+x)), counts.data), "R shared-neighbour counts differ")
    expected = counts.data / (2*k-counts.data)
    if not np.array_equal(x, expected):
        pos = int(np.flatnonzero(x != expected)[0])
        col = int(np.searchsorted(p, pos, side="right") - 1)
        raise ValueError(f"R weight ({i[pos]}, {col}) = {x[pos]!r}, expected {expected[pos]!r}")
    graph = sparse.csc_matrix((x, i, p), shape=(n, n)).tocsr()
    _check(graph.has_canonical_format and not graph.diagonal().any() and (graph != graph.T).nnz == 0,
           "R graph must be symmetric and canonical, without loops")
    components = int(connected_components(graph, directed=False, return_labels=False))
    digest = _csr_hash(graph)
    _check(components == spec["components"] and digest == spec["csr_sha256"], "R graph fingerprint differs")
    return dict(r_n=n, r_edges=graph.nnz//2, r_components=components, r_csr_sha256=digest,
                r_row_id_sha256=id_hash, r_exact_weights=True, r_exact_overlaps=True, r_symmetric=True,
                status="PASS")

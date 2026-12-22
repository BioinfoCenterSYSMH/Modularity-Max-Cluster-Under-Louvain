"""Compare fresh V3 paths against frozen V2 evidence, after blind selection.

Partition names are local. A digest locates a possible match, followed by an
elementwise comparison in original sample order. Fractions and endpoint flags
are retained throughout the path comparison.
"""
from collections import Counter, defaultdict
from dataclasses import dataclass
from datetime import datetime, timezone
from fractions import Fraction as F
import hashlib
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse

from base import OUT, CACHE, HOME, REF, old, csv, save, sha

V2 = REF / "v2/results"
PASS, FAIL, NV = "PASS", "FAIL", "NOT VERIFIED"


def _archive():
    return Path(os.environ.get("MML_V2_HOME", HOME.parent / ".mml-cross-domain"))


def _require(condition, message):
    if not condition:
        raise ValueError(message)


def _verified(path, expected):
    actual = old.file_hash(path)
    _require(expected == actual, f"SHA-256 mismatch at {path}: {expected} vs {actual}")
    return path


def v2_evidence(key):
    """Resolve local supplements only if authenticated by the committed manifests."""
    spec = old.read(V2 / "paths" / key / "manifest.json")
    design = old.read(V2 / "run_manifest.json")["design_sha"]
    home = _archive()
    matrix = home / "v2" / design[:12] / key / "members.npy"
    scores = home / "v2-verified/paths" / key / "candidates.csv"
    return (_verified(matrix, spec["matrix_sha256"]),
            _verified(scores, spec["artifacts"]["candidates.csv"]))


def _graph_digest(g):
    # Match V2 common.build_graph, including row pointer and index widths.
    h = hashlib.sha256()
    for a, t in ((g.shape, "<i8"), (g.indptr, "<i8"), (g.indices, "<i4"), (g.data, "<f8")):
        h.update(np.asarray(a, dtype=t).tobytes())
    return h.hexdigest()


def _inputs(key, ref, new, a, b):
    """Graph statistics are for the unpermuted graph in both implementations."""
    g1, g2 = a["graph"], b["graph"]
    v1 = csv(_verified(ref / "vertices.csv", a["artifacts"]["vertices.csv"]))
    v2 = csv(new / "vertices.csv")
    nn = np.load(CACHE / key / "neighbors.npy", allow_pickle=False)
    graph = sparse.load_npz(CACHE / key / "snn.npz")
    actual_nn = old.digest(nn, "<i4")
    actual_csr = _graph_digest(graph)
    checks = {f: g1[f] == g2.get(f) for f in sorted(g1)}
    checks.update(
        configuration=all(a[f] == b[f] for f in ("dataset", "seed", "k")),
        vertex_map=v1.equals(v2),
        sample_id_order=old.digest(v2.sort_values("original_index").sample_id, "<i8") == g1["row_id_sha256"],
        ordered_neighbors=(nn.shape == (g1["n"], g1["k"]) and actual_nn == g1["neighbor_positions_sha256"]),
        weighted_csr=(actual_csr == g1["csr_sha256"] and graph.nnz == 2 * g1["edges"]),
    )
    # Direct V1 copies exist for k=20. V2 checked them in make_graph().
    source = _archive() / "intermediates" / a["dataset"]
    direct = a["k"] == 20 and all((source / f).is_file() for f in ("snn.npz", "neighbors.npy"))
    if direct:
        prev = sparse.load_npz(source / "snn.npz")
        checks["neighbors_array"] = np.array_equal(nn, np.load(source / "neighbors.npy", allow_pickle=False))
        checks["edge_positions"] = (prev.shape == graph.shape and
                                    np.array_equal(prev.indptr, graph.indptr) and
                                    np.array_equal(prev.indices, graph.indices))
        checks["edge_weights"] = np.array_equal(prev.data, graph.data)
    failed = [f for f, ok in checks.items() if not ok]
    row = dict(key=key, status=FAIL if failed else PASS, failed_fields="|".join(failed),
               comparison="SHA-256 + arrays" if direct else "SHA-256",
               vertex_map=PASS if checks["vertex_map"] else FAIL,
               v3_saved_neighbors_sha256=actual_nn, v3_saved_csr_sha256=actual_csr)
    for col in ("n", "dimensions", "k", "edges", "boundary_tie_rows", "row_id_sha256",
                "features_sha256", "neighbor_positions_sha256", "csr_sha256"):
        row["v2_" + col] = g1[col]
        row["v3_" + col] = g2.get(col)
    return row


def canonical(z):
    """Factorize integer community IDs by first appearance, independently of V2."""
    _require(z.ndim == 1 and z.dtype.kind in "iu", "non-integer or non-vector membership")
    return pd.factorize(z, sort=False)[0].astype("<i4")


@dataclass
class Candidate:
    name: str
    row: int
    q: F
    clusters: int


def _members(matrix_path, candidates, n):
    rows = csv(candidates)
    # Exact columns are read as text even for a small path with no slash in Q.
    q = pd.read_csv(candidates, dtype=str, keep_default_na=False, usecols=["modularity_exact"])
    mat = np.load(matrix_path, mmap_mode="r", allow_pickle=False)
    _require(mat.shape == (len(rows), n), f"Unexpected dimensions in {matrix_path}")
    if "matrix_row" not in rows:
        rows["matrix_row"] = np.arange(len(rows))
    _require(sorted(rows.matrix_row) == list(range(len(rows))), f"Invalid matrix rows in {candidates}")
    idx, candidates_by_hash = {}, {}
    for r, score in zip(rows.itertuples(), q.modularity_exact):
        z = canonical(mat[r.matrix_row])
        digest = sha(z)
        _require(getattr(r, "sha256", digest) == digest, f"Stale digest for {r.partition} in {candidates}")
        _require(r.partition not in idx and digest not in candidates_by_hash, f"Duplicate {r.partition} in {candidates}")
        count = int(z.max()) + 1
        _require(r.n_clusters == count, f"Incorrect cluster count at {r.partition}")
        idx[r.partition] = digest
        candidates_by_hash[digest] = Candidate(r.partition, r.matrix_row, F(score), count)
    return mat, idx, candidates_by_hash


def _flag(text):
    _require(text in ("True", "False"), f"Unknown endpoint flag {text!r}")
    return text == "True"


def _segments(path, ids):
    # CSV inference could round large integers before Fraction sees them.
    raw = pd.read_csv(path, keep_default_na=False, dtype=str)
    rows = [(F(r.lower), None if r.upper == "Inf" else F(r.upper), _flag(r.lower_closed),
             _flag(r.upper_closed), ids[r.partition]) for r in raw.itertuples()]
    _require({s[-1] for s in rows} == set(ids.values()), f"Incomplete partition support in {path}")
    return rows


def _clip(rows, limit=F(6)):
    """Intersect with [0,limit], preserving an isolated endpoint at the cut."""
    out = []
    for a, b, lc, rc, p in rows:
        if a < limit or (a == limit and lc):
            if b is None or b > limit:
                b, rc = limit, True
            out.append((a, b, lc, rc, p))
    return out


def _normalize(rows, limit=None):
    """Check coverage and coalesce connected equal runs without filling holes."""
    merged = []
    for a, b, lc, rc, p in sorted(rows, key=lambda s: (s[0], s[1] != s[0])):
        _require((b is None and not rc) or (b is not None and (a < b or a == b and lc and rc)),
                 f"Invalid segment at {a}, {b}")
        if merged:
            x, end, xlc, erc, prev = merged[-1]
            _require(end == a and (lc or erc), f"Overlap or gap at {end}, {a}")
            _require(prev == p or lc != erc, f"Conflicting owners of {a}")
            if p == prev:
                merged.pop()
                a, lc = x, xlc
        else:
            _require(a == 0 and lc, "Missing closed lower endpoint at zero")
        merged.append((a, b, lc, rc, p))
    _require(merged and merged[-1][1] == limit and merged[-1][3] == (limit is not None),
             "Incorrect terminal interval")
    return merged


def _group(rows):
    groups = defaultdict(list)
    for a, b, lc, rc, p in rows:
        groups[p].append((a, b, lc, rc))
    return groups


def _witness(a, b):
    """First differing event in the joint subdivision, with an exact test point."""
    starts = sorted({s[0] for s in a + b})
    ends = starts[1:] + [a[-1][1]]
    points = []
    for x, y in zip(starts, ends):
        points.append((x, x, "at"))
        if y != x:
            points.append((x, x + 1 if y is None else (x + y) / 2, "right of"))
    points_to_ask = [item[1] for item in points]
    for event, p, q in zip(points, old.query_grid(a, points_to_ask), old.query_grid(b, points_to_ask)):
        if p != q:
            lower, test, kind = event
            return dict(location=f"{kind} {lower}", test_resolution=str(test), v2=p, v3=q)
    return None

def _probes(path, ids, norm):
    rows = pd.read_csv(path, keep_default_na=False, dtype=str)
    observed = {F(r.resolution): (ids[r.partition], r.classification) for r in rows.itertuples()}
    points = sorted(observed)
    _require(len(points) == len(rows), f"Duplicate probes in {path}")
    _require([observed[r][0] for r in points] == old.query_grid(norm, points),
             f"Probe assignments disagree with path in {path}")
    return observed


def _record(level, check, scope, status, details):
    return dict(level=level, check=check, scope=scope, status=status, details=details)


def _save_failure(key, domain, evidence):
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    file = CACHE / "differences" / key / f"{domain}-{stamp}.json"
    old.dump(file, evidence)
    return str(file.relative_to(CACHE))


def _compare_domain(key, domain, baseline, new, cache, spec):
    mat1, ids1, by1, raw1 = baseline
    window = domain == "window"
    limit = F(6) if window else None
    if window:
        raw1 = _clip(raw1)
        new = new / "window"
    mat2, ids2, by2 = _members(cache / ("window.npy" if window else "members.npy"),
                              new / "candidates.csv", spec["graph"]["n"])
    raw2 = _segments(new / "intervals.csv", ids2)
    norm1, norm2 = _normalize(raw1, limit), _normalize(raw2, limit)
    set1, set2 = _group(norm1), _group(norm2)
    matched = set1.keys() & set2.keys()
    missing, extra = set1.keys() - set2.keys(), set2.keys() - set1.keys()
    same_members, bad_q, bad_sets, details = 0, [], [], []
    wrong = {}
    for h in sorted(set1.keys() | set2.keys()):
        x, y = by1.get(h) if h in set1 else None, by2.get(h)
        m = q = eq = False
        if h in matched:
            z1, z2 = canonical(mat1[x.row]), canonical(mat2[y.row])
            m = bool(np.array_equal(z1, z2))
            if not m:
                wrong[h] = np.flatnonzero(z1 != z2).tolist()
            same_members += int(m)
            q, eq = x.q == y.q, set1[h] == set2[h]
            if not q:
                bad_q.append(h)
            if not eq:
                bad_sets.append(h)
        details.append(dict(sha256=h, v2=x.name if x else "", v3=y.name if y else "",
                            membership=PASS if m else FAIL, exact_q=PASS if q else FAIL,
                            resolution_set=PASS if eq else FAIL, v2_runs=len(set1.get(h, ())),
                            v3_runs=len(set2.get(h, ()))))
    _require(len(set1) == (spec["window"] if window else spec)["unique"],
             "Inconsistent V2 domain cardinality")
    member_ok = same_members == len(set1) == len(set2)
    q_ok, set_ok = member_ok and not bad_q, member_ok and not bad_sets
    # A change of IDs alone is not a representation difference.
    split = set_ok and Counter(raw1) != Counter(raw2)
    reordered = set_ok and not split and raw1 != raw2
    witness = _witness(norm1, norm2) if not set_ok else None
    item = dict(key=key, domain=domain)
    scope = f"{key}/{domain}"
    parts = dict(**item, status=PASS if member_ok else FAIL, v2_unique=len(set1), v3_unique=len(set2),
                 membership_equal=same_members, missing=len(missing), extra=len(extra),
                 exact_q=PASS if q_ok else FAIL, q_mismatches=len(bad_q), member_mismatches=len(wrong))
    runs = dict(**item, status=PASS if set_ok else FAIL,
                v2_reference="clipped full path" if window else "full path",
                v2_segments=len(raw1), v3_segments=len(raw2), v2_runs=len(norm1), v3_runs=len(norm2),
                matched_sets=len(matched)-len(bad_sets), different_sets=len(bad_sets),
                missing=len(missing), extra=len(extra), different_splits=split, reordered=reordered,
                first_difference=witness["location"] if witness else "")
    for label, norm, groups in (("v2", norm1, set1), ("v3", norm2, set2)):
        runs[label + "_points"] = sum(a == b for a, b, *_ in norm)
        runs[label + "_disjoint"] = sum(len(v) > 1 for v in groups.values())
        runs[label + "_unbounded"] = sum(s[1] is None for s in norm)
    rows = [
        _record(2, "Canonical membership", scope, parts["status"],
                f"equal={same_members}, missing={len(missing)}, extra={len(extra)}, conflicting={len(wrong)}"),
        _record(2, "Exact Q1", scope, parts["exact_q"],
                f"matched={len(matched)}, unequal Q1={len(bad_q)}"),
        _record(3, "Exact resolution sets", scope, runs["status"],
                f"equal={runs['matched_sets']}, representation change={split or reordered}, "
                f"V2 reference={runs['v2_reference']}"),
    ]
    probe_diff = []
    if not window:
        p1 = _probes(V2 / "paths" / key / "point_checks.csv", ids1, norm1)
        p2 = _probes(new / "point_checks.csv", ids2, norm2)
        _require(len(p1) == spec["point_checks"], "Inconsistent V2 probe count")
        probe_diff = [dict(r=str(r), v2=p1.get(r), v3=p2.get(r))
                      for r in sorted(p1.keys() | p2.keys()) if p1.get(r) != p2.get(r)]
        runs.update(v2_probes=len(p1), v3_probes=len(p2), probe_differences=len(probe_diff))
        rows.append(_record(3, "Rational probes", scope, FAIL if probe_diff else PASS,
                            f"V2={len(p1)}, V3={len(p2)}, differences={len(probe_diff)}"))
    if not set_ok or not q_ok or probe_diff:
        issues = sorted(missing | extra | set(wrong) | set(bad_q) | set(bad_sets))
        evidence = dict(first_difference=witness, missing=sorted(missing), extra=sorted(extra),
                        changed_coordinates=wrong, unequal_q=bad_q, unequal_sets=bad_sets,
                        probes=probe_diff, affected={})
        for h in issues:
            record = {}
            for version, by, groups in (("v2", by1, set1), ("v3", by2, set2)):
                if h in groups:
                    c = by[h]
                    record[version] = dict(partition=c.name, matrix_row=int(c.row), exact_q=str(c.q),
                                           intervals=[(str(a), str(b), lc, rc) for a, b, lc, rc in groups[h]])
            evidence["affected"][h] = record
        runs["evidence"] = _save_failure(key, domain, evidence)
    detail_file = cache / f"comparison_{domain}.csv"
    save(pd.DataFrame(details), detail_file)
    parts["detail_sha256"] = old.file_hash(detail_file)
    return parts, runs, rows


def _baseline(key, spec):
    matrix, candidates = v2_evidence(key)
    folder = V2 / "paths" / key
    for name in ("intervals.csv", "point_checks.csv"):
        _verified(folder / name, spec["artifacts"][name])
    x, ids, by = _members(matrix, candidates, spec["graph"]["n"])
    return x, ids, by, _segments(folder / "intervals.csv", ids)


def _check_current(folder, cache, domain):
    """Authenticate exactly the V3 files used by this domain before comparison."""
    spec = old.read(folder / "manifest.json")
    prefix = "window/" if domain == "window" else ""
    matrix = "window.npy" if prefix else "members.npy"
    _verified(cache / matrix, spec["cache_files"][matrix])
    for name in ("candidates.csv", "intervals.csv"):
        _verified(folder / prefix / name, spec["artifacts"][prefix + name])
    if not prefix:
        _verified(folder / "point_checks.csv", spec["artifacts"]["point_checks.csv"])


def _raw_sources():
    import sklearn
    digits = Path("sklearn/datasets/data/digits.csv.gz")
    archive = old.read(REF / "results/environment.json")["archives_sha256"]
    records = []
    for name, source, v2 in (
        ("Digits bundled features and labels", Path(sklearn.__file__).resolve().parent.parent / digits,
         _archive() / "venv/Lib/site-packages" / digits),
        ("UCI HAR outer archive", HOME / "data/uci-har.zip", archive["uci-har.zip"]),
        ("UCI HAR inner archive", HOME / "data/UCI HAR Dataset.zip", archive["UCI HAR Dataset.zip"]),
    ):
        try:
            expected = old.file_hash(v2) if isinstance(v2, Path) else v2
            actual = old.file_hash(source)
            records.append(_record(1, "Dataset SHA-256", name, PASS if expected == actual else FAIL,
                                   f"V2={expected}, V3={actual}"))
        except FileNotFoundError as e:
            records.append(_record(1, "Dataset SHA-256", name, NV, str(e)))
    return records


def compare(keys):
    """Report available evidence without substituting a count for a member test."""
    inputs, parts, intervals, results = [], [], [], _raw_sources()
    for key in keys:
        ref, new, cache = V2 / "paths" / key, OUT / "paths" / key, CACHE / key
        spec = old.read(ref / "manifest.json")
        try:
            row = _inputs(key, ref, new, spec, old.read(new / "manifest.json"))
            note = row["failed_fields"] or f"{row['v3_n']} observations, {row['v3_edges']} edges, {row['comparison']}"
            if row["status"] == FAIL:
                row["evidence"] = _save_failure(key, "input", row)
        except (OSError, ValueError, KeyError) as e:
            note = str(e)
            row = dict(key=key, status=NV if isinstance(e, FileNotFoundError) else FAIL, failed_fields=note)
            row["evidence"] = _save_failure(key, "input", row)
        inputs.append(row)
        results.append(_record(1, "Features, order, neighbors and weighted graph", key, row["status"], note))
        baseline = None
        for domain in (["halfline", "window"] if "window" in spec else ["halfline"]):
            try:
                if baseline is None:
                    baseline = _baseline(key, spec)
                _check_current(new, cache, domain)
                p, q, checks = _compare_domain(key, domain, baseline, new, cache, spec)
            except (OSError, ValueError, KeyError, AssertionError) as e:
                status = NV if isinstance(e, FileNotFoundError) else FAIL
                evidence = _save_failure(key, domain, dict(status=status, error=repr(e)))
                p = q = dict(key=key, domain=domain, status=status, evidence=evidence)
                checks = [_record(level, name, f"{key}/{domain}", status, f"{e!r} ({evidence})")
                          for level, name in [(2, "Canonical membership and exact Q1"), (3, "Exact resolution sets")]]
            parts.append(p)
            intervals.append(q)
            results.extend(checks)
    for name, data in (("input", inputs), ("partition", parts), ("interval", intervals)):
        save(pd.DataFrame(data), OUT / f"{name}_comparison.csv")
    return results

"""Post-freeze comparison with the published tables and local V2 evidence.

Only the comparator opens historical outputs. P-numbers belong to one run.
The direct comparison of complete membership vectors is in compare_paths.py.
"""
import csv
import json
import math
import os
from collections import defaultdict
from datetime import datetime, timezone
from fractions import Fraction as F
from itertools import zip_longest
from pathlib import Path

import numpy as np
import pandas as pd

from base import CACHE, CFG, HOME, OUT, REF, old, save, sha

V2 = REF / "v2/results"
LOCAL = Path(os.getenv("MML_V2_HOME", HOME.parent / ".mml-cross-domain")) / "v2-verified"
TIMING = {"enumeration_s", "mml_wall_s", "wall_s", "peak_rss_mib"}
CHOICE = ("key", "method", "eligibility", "criterion")
TABLES = {
    "criterion_selection": CHOICE,
    "common_valid_selection": CHOICE,
    "coverage_summary": ("key", "method"),
    "adaptive_search_summary": ("key", "method"),
    "oracle_ari": CHOICE[:-1],
    "ari_gap_decomposition": CHOICE,
}
FULL_TABLES = {
    "graph_sensitivity": ("key",),
    "node_order_sensitivity": ("key",),
    "har_stride2_sensitivity": CHOICE,
    "figure_source_data/a": ("key", "method"),
    "figure_source_data/b": ("dataset", "criterion"),
    "figure_source_data/c": ("activity_id", "cluster"),
    "figure_source_data/d": ("key",),
    "tables/Table_Sx_a": ("dataset", "method"),
    "tables/Table_Sx_b": ("dataset", "criterion"),
}


def rows(path):
    # Keep fractions, large integers, and the shortest round-trip decimals intact.
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def normalized(value):
    """A finite union of exact intervals from the selected-partition annotations."""
    def parse(piece):
        lo, hi = piece[1:-1].split(",")
        return F(lo), math.inf if hi == "Inf" else F(hi), piece[0] == "[", piece[-1] == "]"

    out = []
    for a, b, lc, rc in sorted(map(parse, value.split(" | "))):
        if out:
            l, u, left, right = out[-1]
            if a < u or (a == u and (right or lc)):
                out[-1] = (l, max(u, b), left or (a == l and lc),
                           (u >= b and right) or (b >= u and rc))
                continue
        out.append((a, b, lc, rc))
    return out


def same(field, x, y, criterion=""):
    if x == y:
        return True
    if x in (None, "") or y in (None, ""):
        return False
    if field == "intervals" and (x.startswith(("(", "[")) or y.startswith(("(", "["))):
        return normalized(x) == normalized(y)
    if field in ("value", "exact_value"):
        field = criterion
    # Tolerances apply to regression checks only. They never define a tie.
    if field in ("silhouette", "davies_bouldin"):
        return abs(float(x) - float(y)) < 1e-12
    if field.endswith("_gap"):
        return abs(float(x) - float(y)) <= 5e-16
    if field != "ari_exact" and ("ari" in field.split("_") or field.endswith("_oracle")):
        return abs(float(x) - float(y)) < 1e-14
    try:
        return F(x) == F(y)
    except (ValueError, ZeroDivisionError):
        return False


def pair_rows(before, after, index):
    """Match by experimental condition, ordering any tied choices by canonical digest."""
    def groups(data):
        groups = defaultdict(list)
        for row in data:
            groups[tuple(row[c] for c in index)].append(row)
        return groups

    a, b = groups(before), groups(after)
    for key in sorted(a.keys() | b.keys()):
        def ordered(items):
            return sorted(items, key=lambda row: row.get("sha256", ""))
        for left, right in zip_longest(ordered(a[key]), ordered(b[key]), fillvalue={}):
            yield dict(zip(index, key)), left, right


def differences(a, b):
    if not a or not b:
        return ["missing V3 row" if a else "extra V3 row"]
    # Every P-number has an associated digest, joined below for tables without it.
    return [f for f in a if f not in TIMING | {"partition"} and
            not same(f, a[f], b.get(f), a.get("criterion", ""))]


def matrix_counts(y, z):
    """Rows are original reference labels, columns follow canonical cluster order."""
    return pd.crosstab(np.asarray(y), old.canonical(z))


class Audit:
    def __init__(self, keys):
        self.keys = set(keys)
        self.full = self.keys == {p.name for p in (V2 / "paths").iterdir() if p.is_dir()}
        self.summary = []
        self.reports = defaultdict(list)
        self.failures = []
        self.selected = {}
        for root in (V2, OUT):
            self.selected[root] = {
                (r["key"], r["partition"]): r["sha256"]
                for r in rows(root / "criterion_selection.csv") if r["key"] in self.keys
            }

    def result(self, check, scope, status, details):
        self.summary.append(dict(level=4, check=check, scope=scope, status=status, details=details))

    def failure(self, check, location, a, b):
        self.failures.append(dict(check=check, location=location, reference=a, current=b))

    def table(self, name, index):
        def load(root):
            data = rows(root / (name + ".csv"))
            if not self.full:
                data = [r for r in data if r["key"] in self.keys]
            for r in data:
                if "partition" in r and "sha256" not in r:
                    key = r.get("key", "har_k20")  # Panel c is the HAR silhouette choice.
                    r["sha256"] = self.selected[root][key, r["partition"]]
            return data

        old_rows, new_rows = load(V2), load(OUT)
        errors = 0
        report = {"criterion_selection": "criterion_comparison",
                  "coverage_summary": "coverage_comparison"}.get(name, "science_comparison")
        for condition, a, b in pair_rows(old_rows, new_rows, index):
            diff = differences(a, b)
            if diff:
                self.failure(name, condition, a, b)
                errors += 1
            record = dict(table=name, **condition, status="FAIL" if diff else "PASS", fields=",".join(diff))
            columns = {
                "criterion_comparison": ("partition", "sha256", "n_clusters", "value", "exact_value",
                                         "eligible", "ties", "display", "ari"),
                "coverage_comparison": ("actual_queries", "unique", "attainable", "missed", "coverage",
                                        "eligible_unique", "eligible_reference"),
            }.get(report, ("partition", "sha256", "ari", "ari_exact", "search_gap", "selection_gap", "total_gap"))
            for col in columns:
                if col in a or col in b:
                    record.update({f"v2_{col}": a.get(col), f"v3_{col}": b.get(col)})
            self.reports[report].append(record)
        self.result(name, "all" if self.full else "primary", "FAIL" if errors or not old_rows else "PASS",
                    f"{len(old_rows)} V2 rows, {len(new_rows)} V3 rows, {errors} differing rows")

    def queries(self):
        expected = {p.name for p in (V2 / "queries").glob("*.csv")}
        actual = {p.name for p in (OUT / "queries").glob("*.csv")}
        for name in sorted(expected | actual):
            scope = Path(name).stem
            if name not in expected or name not in actual:
                self.result("query trace", scope, "FAIL", "missing or additional method")
                self.failure("query trace", scope, name in expected, name in actual)
                continue
            paths = [root / "queries" / name for root in (V2, OUT)]
            meta = [old.read(p.with_suffix(".json")) for p in paths]
            fields = ("dataset", "k", "method", "budget", "queries", "termination")
            issues = [k for k in fields if meta[0][k] != meta[1].get(k)]
            if any(old.file_hash(p) != m["trace_sha256"] for p, m in zip(paths, meta)):
                issues.append("trace integrity")
            if issues:
                self.failure("query metadata", scope, *meta)
            a, b = map(rows, paths)
            bad = []
            for pos, (left, right) in enumerate(zip_longest(a, b, fillvalue={}), 1):
                if differences(left, right):
                    bad.append(pos)
                    self.failure("query trace", f"{scope} #{pos}", left, right)
            status = "FAIL" if bad or issues else "PASS"
            self.reports["query_comparison"].append(dict(method=scope, v2_queries=len(a), v3_queries=len(b),
                metadata_differences=",".join(issues), differing_queries=len(bad),
                first_mismatch=bad[0] if bad else "", status=status))
            self.result("query trace", scope, status,
                        f"{len(b)} ordered resolution, membership SHA-256 and exact Q triples, "
                        f"{len(bad)} mismatches, {len(issues)} metadata errors")

    def pools(self, key, mappings):
        """Include the four stride-2 grids replayed from the exact path."""
        ref = LOCAL / "blind" / key / "pools.csv"
        expected = old.read(V2 / "blind" / key / "freeze.json")["pools.csv"]
        if not ref.is_file() or old.file_hash(ref) != expected:
            self.result("candidate pools", key, "NOT VERIFIED", "V2 pool file missing or not authenticated")
            return
        def members(path, hashes):
            return sorted((r["method"], r["resolution_range"], hashes[r["partition"]]) for r in rows(path))
        a = members(ref, mappings[0])
        b = members(OUT / "blind" / key / "pools.csv", mappings[1])
        if a != b:
            self.failure("candidate pools", key, sorted(set(a) - set(b)), sorted(set(b) - set(a)))
        self.result("candidate pools", key, "PASS" if a == b else "FAIL",
                    f"{len(a)} V2 and {len(b)} V3 method-domain-membership records")

    def candidates(self, key):
        from compare_paths import v2_evidence
        from evaluate import ari_fraction, labels
        try:
            prior_matrix, prior_scores = v2_evidence(key)
        except (FileNotFoundError, ValueError) as exc:
            for check in ("candidate scores", "all post hoc ARIs", "candidate pools", "confusion evidence"):
                self.result(check, key, "NOT VERIFIED", str(exc))
            return
        path = OUT / "paths" / key
        info = old.read(path / "manifest.json")
        case = info["dataset"]
        ids = np.array([int(row["sample_id"]) for row in
                        sorted(rows(path / "vertices.csv"), key=lambda r: int(r["original_index"]))])
        y = labels(case, ids)
        counts = np.bincount(y)
        pairs = int((counts * (counts - 1)).sum() // 2)
        matrices = [np.load(p, mmap_mode="r") for p in (prior_matrix, CACHE / key / "members.npy")]
        scores = [rows(p) for p in (prior_scores, path / "candidates.csv")]
        mappings = [{r["partition"]: r["sha256"] for r in data} for data in scores]
        self.pools(key, mappings)
        frames = [{r["sha256"]: r for r in data} for data in scores]
        a, b = frames
        common = a.keys() & b.keys()
        complete = len(common) == len(scores[0]) == len(scores[1])
        if not complete:
            self.failure("candidate roster", key, sorted(a.keys() - common), sorted(b.keys() - common))

        record = dict(key=key, v2_count=len(scores[0]), v3_count=len(scores[1]), matched=len(common))
        failures = 0
        for field in ("silhouette", "davies_bouldin"):
            delta = []
            for h in sorted(common):
                x, z = a[h][field], b[h][field]
                if x and z:
                    delta.append(abs(float(x) - float(z)))
                if not same(field, x, z):
                    self.failure(field, f"{key}/{h}", x, z)
                    failures += 1
            record[field + "_scored"] = len(delta)
            record[field + "_max_abs_error"] = max(delta, default=None)
        record["score_status"] = "PASS" if complete and not failures else "FAIL"
        self.result("candidate scores", key, record["score_status"],
                    f"{len(common)} matched, {failures} score mismatches. Geometry counts "
                    f"{record['silhouette_scored']} silhouette and {record['davies_bouldin_scored']} DB")

        # Local V2 posthoc tables were not committed. Independently authenticate every
        # ARI from the hash-checked V2 matrix, original sample order, and labels.
        history = LOCAL / "posthoc" / (key + ".csv")
        if history.is_file():
            post = [rows(p) for p in (history, OUT / "posthoc" / history.name)]
            ari = [{r["partition"]: r for r in data} for data in post]
            failures = 0
            for h in sorted(common):
                x, z = (lookup.get(frame[h]["partition"], {}) for lookup, frame in zip(ari, frames))
                original = matrices[0][int(a[h]["matrix_row"])]
                reference = ari_fraction(original, y, pairs)
                if (not x or not z or F(x["ari_exact"]) != reference or F(z["ari_exact"]) != reference
                        or not all(same("ari", r["ari"], str(float(reference))) for r in (x, z))):
                    self.failure("candidate ARI", f"{key}/{h}", dict(x, rebuilt=str(reference)), z)
                    failures += 1
            complete &= len(common) == len(post[0]) == len(post[1])
            record.update(v2_posthoc_sha256=old.file_hash(history), ari_checked=len(common),
                          ari_status="PASS" if complete and not failures else "FAIL")
            self.result("all post hoc ARIs", key, record["ari_status"],
                        f"{len(common)} local V2 exact ARIs checked against V2 members and V3, {failures} mismatches")
        else:
            record["ari_status"] = "NOT VERIFIED"
            self.result("all post hoc ARIs", key, "NOT VERIFIED", "No local V2 post hoc table")
        record["status"] = ("FAIL" if record["score_status"] == "FAIL" else record["ari_status"])
        self.reports["candidate_comparison"].append(record)
        if info["k"] == 20 and not info["seed"]:
            self.confusions(key, case, ids, y, matrices, frames)

    def confusions(self, key, case, ids, y, matrices, frames):
        from sklearn.metrics import adjusted_rand_score

        def vector(side, digest):
            r = frames[side][digest]
            z = old.canonical(matrices[side][int(r["matrix_row"])])
            if sha(z) != digest:
                raise ValueError(f"Membership digest mismatch in {key}, {digest}")
            return z

        def check(source, name, reference, current, h0, h1, extra=None):
            ok = reference.equals(current) and h0 == h1 and (extra or {}).get("ari_ok", True)
            status = "PASS" if ok else "FAIL"
            if not ok:
                self.failure(source, f"{key}/{name}",
                             reference.to_csv(), current.to_csv())
            self.reports["confusion_comparison"].append(dict(key=key, evidence=source, item=name,
                reference_sha256=h0, v3_sha256=h1, classes=len(reference),
                clusters=reference.shape[1], cells=reference.size, status=status, **(extra or {})))
            return ok

        # Reconstructed comparisons and pre-existing count tables are separate checks.
        if case in CFG["cohorts"]:
            def choices(root):
                source = rows(root / "criterion_selection.csv")
                source += [dict(r, criterion="oracle") for r in rows(root / "oracle_ari.csv")]
                return {r["criterion"]: r["sha256"] for r in source
                        if r["key"] == key and r["method"] == "halfline"
                        and r["eligibility"] == "2-101" and r["display"] == "True"}
            previous, current = choices(V2), choices(OUT)
            category = "V2 members, reconstructed"
            valid = previous.keys() == current.keys() and bool(previous)
            if not valid:
                self.failure(category, key, previous, current)
            for criterion in sorted(previous.keys() & current.keys()):
                h0, h1 = previous[criterion], current[criterion]
                # V1 and UCI use one-based activities. Digits use 0 through 9.
                truth = y if case == "digits" else y + 1
                ref = matrix_counts(truth, vector(0, h0))
                cur = matrix_counts(truth, vector(1, h1))
                valid &= check(category, criterion, ref, cur, h0, h1)
                for label in cur.index:
                    for group in cur.columns:
                        self.reports["confusion_counts"].append(dict(
                            key=key, criterion=criterion, reference_label=label, cluster=group,
                            v2_count=ref.at[label, group] if group in ref else None,
                            v3_count=cur.at[label, group]))
            self.result("confusion matrices from members", key, "PASS" if valid else "FAIL",
                        f"{len(previous)} full-path choices including oracle. Direct V2 counts in panel c only.")

        # Earlier V1 composition tables are additional independent records at fd5785f.
        # Find corresponding V3 members by V1 canonical digest, never by P-number.
        folder = REF / "results" / case
        digests = {r["partition"]: r["sha256"] for r in rows(folder / "candidates.csv")}
        posthoc = {r["partition"]: r for r in rows(folder / "posthoc_candidates.csv")}
        files = sorted(folder.glob("composition_*.csv"))
        valid = True
        for file in files:
            _, target, partition = file.stem.split("_")
            digest = digests[partition]
            if digest not in frames[1]:
                valid = False
                self.failure("V1 composition", file.name, digest, "missing from V3")
                continue
            reference = pd.read_csv(file, index_col=0)
            reference.columns = reference.columns.astype(int)
            labels = old.har_file("test/subject_test.txt", int)[ids] if target == "subject" else (
                y if target == "digit" else y + 1)
            z = vector(1, digest)
            ari = adjusted_rand_score(labels, z)
            prior_ari = posthoc[partition]["ari_" + target]
            extra = dict(v1_ari=prior_ari, v3_ari=ari, ari_ok=abs(float(prior_ari) - ari) < 1e-14)
            valid &= check("V1 archived counts", file.name, reference, matrix_counts(labels, z),
                           digest, digest, extra)
        status = ("PASS" if valid else "FAIL") if files else "NOT VERIFIED"
        self.result("V1 composition CSVs", key, status, f"{len(files)} tables and accompanying ARIs")

    def finish(self):
        for name, items in self.reports.items():
            save(pd.DataFrame(items), OUT / (name + ".csv"))
        if self.failures:
            stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
            file = OUT / "logs" / f"science_differences_{stamp}.jsonl"
            with file.open("x", encoding="utf-8") as f:
                for failure in self.failures:
                    f.write(json.dumps(failure, ensure_ascii=False) + "\n")
        return self.summary


def compare(keys):
    """Run after evaluation. Primary-only runs omit sensitivity and figure exports."""
    audit = Audit(keys)
    for table, index in (TABLES | (FULL_TABLES if audit.full else {})).items():
        audit.table(table, index)
    audit.queries()
    for key in sorted(audit.keys):
        audit.candidates(key)
    return audit.finish()

"""Exact, side-effect-free path readers and post-enumeration comparisons.

The first-appearance canonicalization, exact clipping, connected runs and
breakpoint witness follow ../../scripts/compare_paths.py. Keeping these pure
operations here avoids importing the V3 launcher, its environment and MML.
The caller authenticates the input files and ensures the same sample order.
"""
from __future__ import annotations

from collections import Counter, defaultdict
import csv
from dataclasses import dataclass, field, replace
from fractions import Fraction as F
import hashlib
import io
import json
from pathlib import Path
import re

import numpy as np
import pandas as pd


PASS, FAIL, NV = "PASS", "FAIL", "NOT VERIFIED"
Segment = tuple[F, F | None, bool, bool, str]


@dataclass(frozen=True)
class Candidate:
    name: str
    row: int
    count: int
    q: F | None
    q_text: str


@dataclass
class PathData:
    n: int
    domain: str
    matrix: np.ndarray | None = None
    entries: dict[str, Candidate] = field(default_factory=dict)
    raw: list[Segment] = field(default_factory=list)
    runs: list[Segment] = field(default_factory=list)
    problems: dict[str, str] = field(default_factory=dict)
    clipped: bool = False
    noncanonical_endpoints: int = 0

    def vector(self, digest):
        return self.matrix[self.entries[digest].row]


def _check(ok, message):
    if not ok:
        raise ValueError(message)


def _canonical(z):
    return pd.factorize(z, sort=False)[0].astype("<i4")


def _rows(path):
    # Never invoke type inference on rational endpoints or scores.
    with path.open(encoding="utf-8-sig", newline="") as stream:
        yield from csv.DictReader(stream)


def _read_members(path, folder):
    x = np.load(folder / "members.npy", allow_pickle=False, mmap_mode="r")
    _check(x.ndim == 2 and x.dtype == np.dtype("<i4") and x.shape[1] == path.n,
           "members.npy must contain one int32 column per observation")
    by_name, seen = {}, set()
    for row in _rows(folder / "candidates.csv"):
        name, pos = row["partition"], int(row["matrix_row"])
        _check(name and name not in by_name, f"Empty or repeated partition ID {name!r}")
        _check(0 <= pos < len(x) and pos not in seen, f"Invalid matrix_row {pos} for {name}")
        seen.add(pos)
        z = _canonical(x[pos])
        h = hashlib.sha256(z.tobytes()).hexdigest()
        _check(not row.get("sha256") or row["sha256"] == h, f"Stale canonical digest at {name}")
        _check(h not in path.entries, f"Duplicate canonical membership at {name} ({h})")
        count = int(z.max()) + 1
        _check(int(row["n_clusters"]) == count, f"Incorrect cluster count at {name}")
        text = (row.get("modularity_exact") or "").strip()
        q = None
        if text not in ("", "NA", "NaN", "None"):
            try:
                q = F(text)
            except (ValueError, ZeroDivisionError):
                path.problems.setdefault("q", f"Invalid exact Q at {name}: {text!r}")
        path.entries[h] = Candidate(name, pos, count, q, text)
        by_name[name] = h
    _check(len(seen) == len(x) > 0, "Candidate table and membership matrix have unequal or zero rows")
    path.matrix = x
    return by_name


def _flag(value):
    _check(value in ("True", "False"), f"Invalid endpoint inclusion flag {value!r}")
    return value == "True"


def _normalize(rows, domain):
    """Require complete ownership, then coalesce touching pieces of one support."""
    merged = []
    # At a shared lower bound an isolated point precedes the open right interval.
    for a, b, lc, rc, h in sorted(rows, key=lambda s: (s[0], s[1] != s[0])):
        _check((b is None and not rc) or (b is not None and (a < b or a == b and lc and rc)),
               f"Invalid endpoints at {a}, {b}")
        if merged:
            x, end, xlc, erc, prev = merged[-1]
            _check(end == a and (lc or erc), f"Overlap or gap at {end}, {a}")
            _check(prev == h or lc != erc, f"Conflicting owners at {a}")
            if prev == h:
                merged.pop()
                a, lc = x, xlc
        else:
            _check(a == 0 and lc, "Missing closed lower endpoint at 0")
        merged.append((a, b, lc, rc, h))
    terminal = (F(6), True) if domain == "window" else (None, False)
    _check(merged and (merged[-1][1], merged[-1][3]) == terminal, "Incorrect terminal interval")
    return merged


def load_path(folder: Path, n: int, domain: str) -> PathData:
    """Load one authenticated export. Unavailable evidence stays distinct from bad data."""
    _check(domain in ("halfline", "window") and n > 0, "Unknown domain or empty graph")
    folder = Path(folder)
    path = PathData(n, domain)
    try:
        ids = _read_members(path, folder)
    except FileNotFoundError as e:
        path.problems["missing_members"] = Path(e.filename).name
    except (KeyError, ValueError, TypeError, EOFError, csv.Error) as e:
        path.problems["members"] = str(e)
    if path.matrix is None:
        path.entries.clear()
        return path
    try:
        for row in _rows(folder / "intervals.csv"):
            h = ids[row["partition"]]
            if "n_clusters" in row:
                _check(int(row["n_clusters"]) == path.entries[h].count,
                       f"Wrong interval cluster count for {row['partition']}")
            a = F(row["lower"])
            b = None if row["upper"] == "Inf" else F(row["upper"])
            path.noncanonical_endpoints += int(row["lower"] != str(a)) + int(b is not None and row["upper"] != str(b))
            path.raw.append((a, b, _flag(row["lower_closed"]), _flag(row["upper_closed"]), h))
        _check({s[-1] for s in path.raw} == set(path.entries), "Missing partition support")
        path.runs = _normalize(path.raw, domain)
    except FileNotFoundError:
        path.problems["missing_intervals"] = "intervals.csv"
    except (KeyError, ValueError, TypeError, ZeroDivisionError, csv.Error) as e:
        path.problems["intervals"] = str(e)
    return path


def clip(path: PathData) -> PathData:
    """Restrict the half-line to [0,6] including a possible singleton at 6."""
    _check(path.domain == "halfline", "Only half-lines may be clipped")
    if not path.runs:
        return replace(path, domain="window", clipped=True, matrix=None, entries={}, raw=[],
                       problems={**path.problems, "missing_members": "Cannot derive the window"})
    rows = []
    for a, b, lc, rc, h in path.raw:
        if a < 6 or (a == 6 and lc):
            if b is None or b > 6:
                b, rc = F(6), True
            rows.append((a, b, lc, rc, h))
    entries = {s[-1]: path.entries[s[-1]] for s in rows}
    return replace(path, domain="window", clipped=True, entries=entries, raw=rows,
                   runs=_normalize(rows, "window"), noncanonical_endpoints=0)


def _group(rows):
    groups = defaultdict(list)
    for a, b, lc, rc, h in rows:
        groups[h].append((a, b, lc, rc))
    return groups


def _owner(rows, pos, r):
    while True:
        _, b, _, rc, h = rows[pos]
        if b is None or r < b or (r == b and rc):
            return pos, h
        pos += 1


def _witness(ref, other):
    """Earliest differing point or right-hand interval, with a rational witness."""
    starts = sorted({s[0] for s in ref + other})
    ends = starts[1:] + [ref[-1][1]]
    i = j = 0
    for a, b in zip(starts, ends):
        for where, r in (("at", a), ("right of", a + 1 if b is None else (a+b)/2)):
            if where == "right of" and b == a:
                continue
            i, h = _owner(ref, i, r)
            j, k = _owner(other, j, r)
            if h != k:
                return dict(location=f"{where} {a}", resolution=str(r), ref=h, other=k)
    return None


def _store(folder, prefix, data, extension):
    """Keep earlier discrepancies if a subsequent comparison produces new evidence."""
    digest = hashlib.sha256(data).hexdigest()
    name = f"{prefix}_{digest[:12]}.{extension}"
    path = folder / name
    if path.exists():
        _check(path.read_bytes() == data, f"Existing evidence differs at {name}")
    else:
        with path.open("xb") as out:
            out.write(data)
    return name, digest


def _support(path, group, digest):
    if digest not in path.entries:
        return None
    c = path.entries[digest]
    return dict(partition=c.name, row=c.row, clusters=c.count, q=c.q_text,
                intervals=[(str(a), "Inf" if b is None else str(b), lc, rc)
                           for a, b, lc, rc in group.get(digest, ())])

def compare(ref: PathData, other: PathData, key: str, domain: str,
            comparison: str, details: Path) -> tuple[dict, dict]:
    """Compare full canonical vectors, exact scores and complete resolution sets."""
    _check(ref.domain == other.domain == domain and ref.n == other.n, "Path scopes differ")
    prefix = re.sub(r"[^A-Za-z0-9._-]", "_", f"{key}_{domain}_{comparison}")[:80]
    details = Path(details)
    details.mkdir(parents=True, exist_ok=True)
    issues = set(ref.problems) | set(other.problems)
    members_available = ref.matrix is not None and other.matrix is not None
    runs_available = bool(ref.runs and other.runs)
    a, b = _group(ref.runs), _group(other.runs)
    missing = ref.entries.keys() - other.entries.keys() if members_available else set()
    extra = other.entries.keys() - ref.entries.keys() if members_available else set()
    common = ref.entries.keys() & other.entries.keys()
    unequal_members, unequal_sets, unequal_q, unavailable_q = set(), set(), set(), set()
    id_changes = row_changes = label_changes = q_repr = 0
    buffer = io.StringIO(newline="")
    writer = csv.writer(buffer, lineterminator="\n")
    writer.writerow(("sha256", "ref_partition", "other_partition", "ref_row", "other_row",
                     "ref_clusters", "other_clusters", "membership", "raw_labels_equal",
                     "exact_q", "resolution_set", "ref_runs", "other_runs"))
    for h in sorted(ref.entries.keys() | other.entries.keys()):
        x, y = ref.entries.get(h), other.entries.get(h)
        mem = FAIL if members_available else NV
        support = FAIL if runs_available else NV
        q, labels = NV, ""
        if x and y:
            id_changes += int(x.name != y.name)
            row_changes += int(x.row != y.row)
            u, v = ref.vector(h), other.vector(h)
            labels = np.array_equal(u, v)
            label_changes += int(not labels)
            # A matching digest is only a lookup key, never the decision.
            if x.count == y.count and np.array_equal(_canonical(u), _canonical(v)):
                mem = PASS
            else:
                unequal_members.add(h)
            if x.q is None or y.q is None:
                unavailable_q.add(h)
            elif x.q != y.q:
                q = FAIL
                unequal_q.add(h)
            else:
                q = PASS
                q_repr += int(x.q_text != y.q_text)
            if runs_available:
                if a[h] == b[h]:
                    support = PASS
                else:
                    unequal_sets.add(h)
        writer.writerow((h, x.name if x else "", y.name if y else "",
                         x.row if x else "", y.row if y else "",
                         x.count if x else "", y.count if y else "", mem, labels, q, support,
                         len(a.get(h, ())), len(b.get(h, ()))))
    file, sha = _store(details, prefix, buffer.getvalue().encode("utf-8"), "csv")
    membership_status = FAIL if "members" in issues or missing or extra or unequal_members else (
        PASS if members_available else NV)
    q_status = FAIL if "q" in issues or unequal_q else (
        PASS if membership_status == PASS and not unavailable_q else NV)
    interval_status = FAIL if "intervals" in issues or unequal_sets or (runs_available and missing | extra) else (
        PASS if runs_available and membership_status == PASS else NV)

    # Only equivalent paths can have purely representational differences.
    same = interval_status == PASS
    different_splits = same and Counter(ref.raw) != Counter(other.raw)
    reordered = same and not different_splits and ref.raw != other.raw
    witness = _witness(ref.runs, other.runs) if runs_available and not same else None
    scope = dict(key=key, domain=domain, comparison=comparison, ref_clipped=ref.clipped,
                 other_clipped=other.clipped, detail_file=file, detail_sha256=sha, evidence="")
    parts = dict(**scope, status=membership_status, q_status=q_status,
                 ref_unique=len(ref.entries) if ref.matrix is not None else "",
                 other_unique=len(other.entries) if other.matrix is not None else "",
                 membership_equal=len(common)-len(unequal_members), member_mismatches=len(unequal_members),
                 missing=len(missing) if members_available else "", extra=len(extra) if members_available else "",
                 id_changes=id_changes, row_changes=row_changes, raw_label_changes=label_changes,
                 q_equal=len(common)-len(unequal_q)-len(unavailable_q), q_mismatches=len(unequal_q),
                 q_unavailable=len(unavailable_q), q_representation_changes=q_repr)
    intervals = dict(**scope, status=interval_status, missing=parts["missing"], extra=parts["extra"],
                     matched_sets=len(common)-len(unequal_sets) if runs_available else "",
                     different_sets=len(unequal_sets) if runs_available else "",
                     different_splits=different_splits if same else "", reordered=reordered if same else "",
                     first_difference=witness["location"] if witness else "",
                     witness_resolution=witness["resolution"] if witness else "")
    for label, path, group in (("ref", ref, a), ("other", other, b)):
        coverage = FAIL if "intervals" in path.problems else PASS if path.runs else NV
        intervals.update({
            label + "_coverage": coverage,
            label + "_segments": len(path.raw) if path.raw else "",
            label + "_runs": len(path.runs) if path.runs else "",
            label + "_points": sum(l == u for l, u, *_ in path.runs) if path.runs else "",
            label + "_disjoint": sum(len(runs) > 1 for runs in group.values()) if path.runs else "",
            label + "_unbounded": sum(s[1] is None for s in path.runs) if path.runs else "",
            label + "_noncanonical_endpoints": path.noncanonical_endpoints if not path.clipped else "",
        })
    if issues or FAIL in (membership_status, q_status, interval_status):
        affected = sorted(missing | extra | unequal_members | unequal_sets | unequal_q)
        evidence = dict(ref_issues=ref.problems, other_issues=other.problems, first_difference=witness,
                        missing=sorted(missing), extra=sorted(extra), unequal_q=sorted(unequal_q),
                        unequal_members=sorted(unequal_members), unequal_sets=sorted(unequal_sets),
                        differences={h: dict(ref=_support(ref, a, h), other=_support(other, b, h))
                                     for h in affected})
        if witness:
            left = _canonical(ref.vector(witness["ref"]))
            right = _canonical(other.vector(witness["other"]))
            witness["different_positions_zero_based"] = np.flatnonzero(left != right).tolist()
        payload = (json.dumps(evidence, indent=2, ensure_ascii=False) + "\n").encode("utf-8")
        parts["evidence"] = intervals["evidence"] = _store(details, prefix, payload, "json")[0]
    return parts, intervals

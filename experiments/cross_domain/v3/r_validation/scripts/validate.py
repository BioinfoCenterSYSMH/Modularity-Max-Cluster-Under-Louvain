"""Compare authenticated evidence. Never called by the R enumeration process."""
import argparse
import csv
from pathlib import Path
import shutil
from execute import V3, ROOT, KEYS, DOMAINS, now, check, sha, hashes, read, save
from collections import Counter
from itertools import zip_longest

from compare import PASS, FAIL, NV, load_path, clip, compare, _group
from references import python_a, python_b


def table(target, rows):
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with target.open("x", encoding="utf-8", newline="") as stream:
        out = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def boundaries(ref, other):
    """Count individual endpoint/flag differences on ordered runs of each matched partition."""
    if not ref.runs or not other.runs:
        return {}
    a, b = _group(ref.runs), _group(other.runs)
    counts = [0] * 4
    for h in a.keys() & b.keys():
        for s, t in zip_longest(a[h], b[h]):
            for i in range(4):
                counts[i] += int(s is None or t is None or s[i] != t[i])
    def points(path):
        return {(x, h) for x, y, _, _, h in path.runs if x == y}
    return dict(lower_mismatches=counts[0], upper_mismatches=counts[1],
                lower_closed_mismatches=counts[2], upper_closed_mismatches=counts[3],
                endpoint_mismatches=counts[0]+counts[1], boundary_inclusion_mismatches=counts[2]+counts[3],
                isolated_point_mismatches=len(points(ref) ^ points(other)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("work", "stage", "v3-home", "v2-home"):
        parser.add_argument("--" + name, type=lambda p: Path(p).resolve(), required=name in ("work", "stage"))
    args = parser.parse_args()
    work, stage = args.work, args.stage
    meta = read(work / "complete.json")
    check({(r["key"], r["domain"]) for r in meta["timings"]} == {(k,d) for k in KEYS for d in DOMAINS}
          and len(meta["timings"]) == 4, "All four R runs must be complete")
    check(all(meta["outputs"][k] == hashes(work / k) for k in KEYS), "R evidence changed")
    check(meta["v3_run_manifest_sha256"] == sha(V3 / "results/run_manifest.json"), "V3 archive changed")
    check(meta["smoke"]["status"] == PASS and all(x["status"] == PASS for x in meta["inputs"].values()),
          "Input or smoke test failed")
    started = now()
    stage.mkdir(parents=True)
    results = stage / "results"
    shutil.copytree(work / "results", results)
    records = read(V3 / "results/run_manifest.json")
    meta.update(comparison_start_utc=started, complete_sha256=sha(work / "complete.json"),
                wrapper_sha256=sha(ROOT / "run.ps1"),
                comparison_code=hashes(ROOT / "scripts"), references={},
                python_b={**{k: records["distribution"][k] for k in ("name","version","source","native_algorithm")},
                          "worker_sha256": records["identity"]["worker"]},
                python_a=records["historical"])
    partitions, intervals, summary, points, integrity = [], [], [], [], []

    def status(key, domain, source, test, value, note=""):
        summary.append(dict(key=key, domain=domain, comparison=source, test=test, status=value, note=note))

    def pair(left, right, scope):
        domain = right.domain
        p, i = compare(left, right, key, domain, scope, results / "details")
        i.update(boundaries(left, right))
        partitions.append(p)
        intervals.append(i)
        status(key, domain, scope, "canonical_memberships", p["status"])
        status(key, domain, scope, "exact_resolution_sets", i["status"])
        status(key, domain, scope, "exact_Q1", p["q_status"])
        print(key, domain, scope, p["status"], i["status"], p["q_status"], p["membership_equal"], flush=True)
        if p["evidence"]:
            print("See", p["evidence"], left.problems, right.problems, flush=True)

    for key in KEYS:
        row = meta["inputs"][key]
        n = row["n"]
        status(key, "both", "B_vs_C", "ordered_weighted_graph", row["status"])
        r = {}
        for d in DOMAINS:
            folder = work / key / d
            path = r[d] = load_path(folder, n, d)
            export = results / "paths" / key / d
            export.mkdir(parents=True)
            for f in ("candidates.csv", "intervals.csv", "enumeration.json"):
                shutil.copyfile(folder / f, export / f)
            valid = PASS if path.runs and path.matrix is not None else FAIL
            groups = _group(path.runs)
            count = [v.count for v in path.entries.values()]
            integrity.append(dict(key=key, domain=d, status=valid, unique=len(count),
                    min_clusters=min(count, default=""), max_clusters=max(count, default=""),
                    raw_intervals=len(path.raw), normalized_intervals=len(path.runs),
                    disjoint_partitions=sum(len(s)>1 for s in groups.values()),
                    unbounded=sum(s[1] is None for s in path.runs),
                    isolated_points=sum(s[0]==s[1] for s in path.runs),
                    supported_partitions=len(groups),
                    duplicate_memberships=0 if valid==PASS else "",
                    gaps=0 if valid==PASS else "", conflicting_owners=0 if valid==PASS else "",
                    problems=str(path.problems) if path.problems else ""))
            status(key, d, "C", "path_integrity", valid)
            for x, y, lc, rc, h in path.runs:
                if x == y:
                    points.append(dict(key=key, domain=d, partition=path.entries[h].name,
                                       membership_sha256=h, resolution=str(x), lower_closed=lc, upper_closed=rc))
        pair(clip(r["halfline"]), r["window"], "C_clip_vs_C")
        b_info = python_b(work, stage, key, args.v3_home, meta["workers"])
        b = {d: load_path(stage / key / "B" / d, n, d) for d in DOMAINS}
        for d in DOMAINS:
            pair(b[d], r[d], "B_vs_C")
        pair(clip(b["halfline"]), r["window"], "B_clip_vs_C")
        a_info = python_a(work, stage, key, args.v2_home)
        meta["references"][key] = dict(A=a_info, B=b_info)
        status(key, "both", "A_vs_C", "graph_metadata_and_vertex_order", a_info["status"])
        if a_info["status"] == PASS:
            a = load_path(stage / key / "A/halfline", n, "halfline")
            pair(a, r["halfline"], "A_vs_C")
            pair(clip(a), r["window"], "A_clip_vs_C")
        else:
            for d, scope in zip(DOMAINS, ("A_vs_C", "A_clip_vs_C")):
                for test in ("canonical_memberships", "exact_resolution_sets", "exact_Q1"):
                    status(key, d, scope, test, NV, a_info["reason"])
        status(key, "window", "A_standalone_vs_C", "independent_V2_window", NV,
               "The V2 archive lacks standalone window vectors and exact supports. See A_clip_vs_C.")
    for name, rows in [("input_comparison", meta["inputs"].values()), ("runtime_summary", meta["timings"]),
                       ("path_integrity", integrity), ("partition_comparison", partitions),
                       ("interval_comparison", intervals), ("validation_summary", summary),
                       ("isolated_points", points)]:
        if rows:
            table(results / (name + ".csv"), list(rows))
    meta.update(comparison_end_utc=now(), checks=dict(Counter(x["status"] for x in summary)),
                result_sha256=hashes(results))
    save(results / "run_manifest.json", meta)
    print(meta["checks"])
    if any(row["status"] == FAIL or (row["status"] == NV and not row["comparison"].startswith("A"))
           for row in summary):
        raise SystemExit(1)


if __name__ == "__main__":
    main()

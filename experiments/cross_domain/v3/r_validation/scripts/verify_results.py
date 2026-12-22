"""Offline integrity check of the public evidence. Requires only Python 3.12."""
import argparse
import csv
import hashlib
import json
from pathlib import Path


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def verify(root, source=True):
    m = json.loads((root / "run_manifest.json").read_bytes())
    for name, expected in m["result_sha256"].items():
        check(sha(root / name) == expected, name)
    if source:
        code = Path(__file__).resolve().parent
        for name, expected in {**m["comparison_code"], **m["code"]}.items():
            check(sha(code / name) == expected, name)
        check(sha(code.parent / "run.ps1") == m["wrapper_sha256"], "run.ps1")
    for row in rows(root / "partition_comparison.csv"):
        path = root / "details" / row["detail_file"]
        check(sha(path) == row["detail_sha256"], path)
        if row["status"] == "PASS":
            data = rows(path)
            check(len(data) == int(row["membership_equal"]) == int(row["ref_unique"])
                  == int(row["other_unique"]) == len({d["sha256"] for d in data}), path)
            check(all(d["membership"] == "PASS" and d["ref_clusters"] == d["other_clusters"]
                      for d in data), path)
            if row["q_status"] == "PASS":
                check(all(d["exact_q"] == "PASS" for d in data), path)
    for row in rows(root / "interval_comparison.csv"):
        if row["status"] == "PASS":
            data = rows(root / "details" / row["detail_file"])
            check(all(d["resolution_set"] == "PASS" and d["ref_runs"] == d["other_runs"]
                      for d in data) and len(data) == int(row["matched_sets"]), row["comparison"])
            check(all(int(row[k]) == 0 for k in ("different_sets", "endpoint_mismatches",
                      "boundary_inclusion_mismatches", "isolated_point_mismatches")), row["key"])
    for row in rows(root / "runtime_summary.csv"):
        folder = "paths/" + row["key"] + "/" + row["domain"] + "/"
        for name in ("intervals.csv", "candidates.csv", "enumeration.json"):
            check(sha(root / (folder + name)) == m["outputs"][row["key"]][row["domain"] + "/" + name], folder)
        check(len(rows(root / (folder + "intervals.csv"))) == int(row["intervals"]), folder)
        check(len(rows(root / (folder + "candidates.csv"))) == int(row["partitions"]), folder)
    print("Verified", len(m["result_sha256"]), "file digests and comparison tables.", m["checks"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", nargs="?", type=Path, default=Path(__file__).resolve().parents[1] / "results")
    verify(parser.parse_args().root)

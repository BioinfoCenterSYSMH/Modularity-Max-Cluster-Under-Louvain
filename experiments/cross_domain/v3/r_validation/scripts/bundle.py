"""Collect public tables from an archive comparison and an optional clean replay."""
import argparse
from pathlib import Path
import shutil

import numpy as np

from execute import DOMAINS, KEYS, hashes, check, read, save, sha
from validate import table
from verify_results import verify, rows


def replay_rows(meta, replay):
    by_scope = {(r["key"], r["domain"]):r for r in replay["timings"]}
    for key in KEYS:
        proof = replay["references"][key]["B"]
        check(proof["mode"] == "rebuild" and replay["inputs"][key]["input_source"] == "raw rebuild",
              "Replay used a cached input or reference")
        for domain in DOMAINS:
            run = proof["runs"][domain]
            rt = by_scope[key, domain]
            same = {name.split(".")[0] + "_equal": meta["outputs"][key][domain+"/"+name] ==
                    replay["outputs"][key][domain+"/"+name]
                    for name in ("members.npy", "intervals.csv", "candidates.csv")}
            same.update(csr_equal=meta["inputs"][key]["csr_sha256"] == replay["inputs"][key]["csr_sha256"],
                        dll_equal=meta["R"]["dll_sha256"] == replay["R"]["dll_sha256"],
                        worker_equal=meta["python_b"]["worker_sha256"] == run["native_sha256"],
                        python_matrix_equal=run["archived_matrix_bytes_equal"],
                        python_intervals_equal=run["archived_interval_bytes_equal"])
            # Byte identity is an additional reproducibility test, separate from set equality.
            yield dict(key=key, domain=domain, r_elapsed_s=rt["elapsed_s"], python_elapsed_s=run["wall_s"],
                       byte_identity="PASS" if all(same.values()) else "FAIL", **same)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--stage", type=Path, required=True)
    parser.add_argument("--replay-stage", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    a = parser.parse_args()
    source = a.stage / "results"
    verify(source)
    meta = read(source / "run_manifest.json")
    check(meta["complete_sha256"] == sha(a.work / "complete.json"), "Wrong primary run")
    check(not a.out.exists(), "Use a new destination")
    shutil.copytree(source, a.out, ignore=shutil.ignore_patterns("run_manifest.json"))
    if a.replay_stage:
        replay = a.replay_stage / "results"
        verify(replay, source=False)
        other = read(replay / "run_manifest.json")
        check(other["checks"].get("FAIL", 0) == 0, "Replay discrepancies. Inspect its comparison tables.")
        check(all(row["status"] == "PASS" for row in rows(replay / "validation_summary.csv")
                  if not row["comparison"].startswith("A")), "Incomplete replay")
        replay_dir = a.out / "replay"
        replay_dir.mkdir()
        for name in ("run_manifest.json", "input_comparison.csv", "runtime_summary.csv", "validation_summary.csv"):
            shutil.copyfile(replay / name, replay_dir / name)
        table(replay_dir / "byte_comparison.csv", list(replay_rows(meta, other)))
    labels = []
    for key in KEYS:
        for domain in DOMAINS:
            fn = domain + "/members.npy"
            r = a.work / key / fn
            b = a.stage / key / "B" / fn
            check(sha(r) == meta["outputs"][key][fn] and
                  sha(b) == meta["references"][key]["B"]["runs"][domain]["hashes"]["members.npy"],
                  "Unexpected matrix digest")
            u = np.load(r, mmap_mode="r", allow_pickle=False)
            v = np.load(b, mmap_mode="r", allow_pickle=False)
            labels.append(dict(key=key, domain=domain, cells=u.shape[1], partitions=len(u),
                               r_min=u.min(), b_min=v.min(), exact_plus_one=np.array_equal(u, v+1)))
    table(a.out / "label_representation.csv", labels)
    meta["archive_comparison_manifest_sha256"] = sha(source / "run_manifest.json")
    meta["result_sha256"] = hashes(a.out)
    save(a.out / "run_manifest.json", meta)
    verify(a.out)


if __name__ == "__main__":
    main()

"""Summarize the eight independently saved server result.json files in ABBA order.

Arguments: output.json, then tile 17's four paths and tile 379's four paths.
Only whitelisted measurements and hashes are copied into the public summary.
"""
import hashlib
import json
import sys
from pathlib import Path
from statistics import mean


def summarize(paths):
    assert len(paths) == 8
    runs = []
    for path in paths:
        buf = Path(path).read_bytes()
        rec = json.loads(buf)
        row = {k: rec[k] for k in (
            "tile", "arena", "lo", "hi", "full_wall", "full_cpu", "prep", "native", "native_cpu",
            "seal", "merge", "peak_rss_kib", "partitions", "intervals", "identical_four_tables",
            "dll", "reference_sha")}
        row["raw_sha256"] = hashlib.sha256(buf).hexdigest()
        assert row["identical_four_tables"] is True and row["full_wall"] > 0 and row["native"] > 0
        assert 0 < row["peak_rss_kib"] < 100 * 1024**2
        runs.append(row)
    assert len({r["dll"] for r in runs}) == 1
    windows = {}
    for j, (tile, p, n) in enumerate([(17, 79, 88), (379, 6, 6)]):
        rows = runs[4*j:4*j+4]
        assert [(r["tile"], r["arena"]) for r in rows] == [(tile,a) for a in (2,12,12,2)]
        assert {(r["partitions"], r["intervals"]) for r in rows} == {(p,n)}
        assert len({(r["reference_sha"],r["lo"],r["hi"]) for r in rows}) == 1
        w = dict(partitions=p, intervals=n, runs_ABBA=rows)
        for label, sub in (("baseline",[rows[0],rows[3]]),("candidate",rows[1:3])):
            w[label] = dict(full_s=mean(r["full_wall"] for r in sub),
                            native_s=mean(r["native"] for r in sub),
                            avg_native_cpu=mean(r["native_cpu"]/r["native"] for r in sub),
                            max_peak_rss_gib=max(r["peak_rss_kib"] for r in sub) / 1024**2)
        w["pair_speedups"] = [rows[0]["full_wall"]/rows[1]["full_wall"],rows[3]["full_wall"]/rows[2]["full_wall"]]
        w["mean_speedup"] = w["baseline"]["full_s"]/w["candidate"]["full_s"]
        windows[str(tile)] = w
    passed = (min(windows["17"]["pair_speedups"]) > 1 and
              1/windows["17"]["mean_speedup"] <= .95 and 1/windows["379"]["mean_speedup"] <= 1.05)
    return dict(workers=10, cells=44256, edges=8205540, memory_limit_gib=100, timing_pass=passed,
                windows=windows)


if __name__ == "__main__":
    dest = Path(sys.argv[1])
    with dest.open("x", encoding="utf-8") as f:
        f.write(json.dumps(summarize(sys.argv[2:]), indent=2) + "\n")

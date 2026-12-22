"""Stage authenticated Python records after *all* four R enumerations have finished."""
import csv
import hashlib
import io
import json
import shutil

from execute import A_ARCHIVE, B_SOURCE, DOMAINS, V3, git, read, sha, check, hashes


def digest(data):
    return hashlib.sha256(data).hexdigest()


def validate_rows(work, key, vertices):
    rows = list(csv.DictReader(io.StringIO(vertices.decode("utf-8-sig"))))
    ids = (work / key / "graph/ids.txt").read_text().splitlines()
    check(len(rows) == len(ids) and all(int(r["position"]) == int(r["original_index"]) == j
          and r["sample_id"] == label for j, (r, label) in enumerate(zip(rows, ids))),
          "Reference row mapping differs for " + key)


def check_copy(src, dest, expected):
    shutil.copyfile(src, dest)
    check(sha(dest) == expected, "Reference digest mismatch for " + str(src))


def python_b(work, stage, key, home, workers):
    manifest = read(V3 / "results/run_manifest.json")
    check(manifest["identity"]["commit"] == B_SOURCE and
          manifest["distribution"]["version"] == "0.3.1b13", "Unexpected Python B build")
    archive = V3 / "results/paths" / key
    check(sha(archive / "manifest.json") == manifest["paths"][key]["manifest_sha256"],
          "B path manifest mismatch")
    spec = read(archive / "manifest.json")
    check(spec["graph"] == manifest["paths"][key]["graph"], "B graph metadata mismatch")
    vertices = (archive / "vertices.csv").read_bytes()
    check(digest(vertices) == spec["artifacts"]["vertices.csv"], "B vertex digest mismatch")
    validate_rows(work, key, vertices)
    provenance = {"manifest_sha256": sha(archive / "manifest.json"), "vertices_sha256": digest(vertices),
                  "mode": "archive" if home else "rebuild", "runs": {}}
    for domain in DOMAINS:
        dest = stage / key / "B" / domain
        full = domain == "halfline"
        prefix = "" if full else "window/"
        array = "members.npy" if full else "window.npy"
        if home:
            dest.mkdir(parents=True)
            check_copy(home / "cache" / key / array, dest / "members.npy", spec["cache_files"][array])
            for f in ("intervals.csv", "candidates.csv"):
                root = home / "run/paths" / key if full and f == "candidates.csv" else archive
                check_copy(root / (prefix + f), dest / f, spec["artifacts"][prefix + f])
            provenance["runs"][domain] = {"hashes": hashes(dest)}
        else:
            from rebuild import rebuild
            provenance["runs"][domain] = rebuild(work / key / "graph", dest, domain, workers)
        # Independent byte checks against the archived matrices and interval CSVs.
        # An identifier or record-order difference is not a semantic mismatch.
        provenance["runs"][domain].update(
            archived_matrix_bytes_equal=sha(dest / "members.npy") == spec["cache_files"][array],
            archived_interval_bytes_equal=sha(dest / "intervals.csv") == spec["artifacts"][prefix + "intervals.csv"])
    return provenance


def v2file(name):
    return git("show", A_ARCHIVE + ":experiments/cross_domain/v2/results/" + name)


def python_a(work, stage, key, home):
    if not home:
        return {"status": "NOT VERIFIED", "reason": "Optional V2 local supplements were not supplied"}
    prefix = "paths/" + key + "/"
    raw = v2file(prefix + "manifest.json")
    spec = json.loads(raw)
    run = v2file("run_manifest.json")
    design = json.loads(run)["design_sha"]
    check(spec["graph"] == read(V3 / "results/paths" / key / "manifest.json")["graph"],
          "A and B graph metadata differ")
    vertices = v2file(prefix + "vertices.csv")
    check(digest(vertices) == spec["artifacts"]["vertices.csv"], "A vertex digest mismatch")
    validate_rows(work, key, vertices)
    dest = stage / key / "A/halfline"
    dest.mkdir(parents=True)
    matrix = home / "v2" / design[:12] / key / "members.npy"
    table = home / "v2-verified/paths" / key / "candidates.csv"
    if not matrix.is_file() or not table.is_file():
        return {"status": "NOT VERIFIED", "reason": "Local V2 membership or row index missing"}
    check_copy(matrix, dest / "members.npy", spec["matrix_sha256"])
    check_copy(table, dest / "candidates.csv", spec["artifacts"]["candidates.csv"])
    data = v2file(prefix + "intervals.csv")
    check(digest(data) == spec["artifacts"]["intervals.csv"], "A interval digest mismatch")
    (dest / "intervals.csv").write_bytes(data)
    return dict(status="PASS", design=design, run_manifest_sha256=digest(run),
                manifest_sha256=digest(raw), vertices_sha256=digest(vertices), hashes=hashes(dest))

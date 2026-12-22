"""Run the R release on graph-only inputs. Comparison with archives is a later process."""
import os
THREADS = {p + "_NUM_THREADS": "1" for p in ["OMP", "OPENBLAS", "MKL", "NUMEXPR", "BLIS"]}
os.environ.update(THREADS)
import argparse
import csv
from datetime import datetime, timezone
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import platform
import shutil
import importlib.metadata
import subprocess
import sys
from time import perf_counter
from zipfile import ZipFile

import numpy as np
import psutil
import graphs

ROOT = Path(__file__).resolve().parents[1]
V3 = ROOT.parent
REPO = V3.parents[2]
TAG = "v0.3.1.9080"
RELEASE = "ff59487250557d6c07418efc9e108741ceea7bc8"
B_SOURCE = "2483410daa53d1ca23625c5baee610152559d36a"
B_ARCHIVE = "0df2da0f0fdad60b06be0ff14ae8c2a84562108d"
A_ARCHIVE = "fd5785f388fa3a618cfd72321fe0d2d4fdeb34e2"
URL = ("https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/"
       "releases/download/v0.3.1.9080/MML_0.3.1.9080.zip")
ZIP_HASH = "cf1cf579a6dd0a93386726f3a2842a20a0da1796f1ebdb96779addc429aff3ef"
KEYS = ("digits_k20", "har_k20")
DOMAINS = ("halfline", "window")


def check(ok, error):
    if not ok:
        raise ValueError(error)


def git(*args):
    return subprocess.check_output(["git", "-C", str(REPO), *args])


def now():
    return datetime.now(timezone.utc).isoformat(timespec="milliseconds")


def sha(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def hashes(folder):
    return {p.relative_to(folder).as_posix(): sha(p) for p in sorted(folder.rglob("*"))
            if p.is_file() and "__pycache__" not in p.parts}


def save(file, record):
    file.write_text(json.dumps(record, ensure_ascii=False, indent=2) + "\n", encoding="utf8", newline="\n")


def read(file):
    return json.loads(file.read_bytes())


def package(lib, archive):
    check(sha(archive) == ZIP_HASH, "Unexpected official R binary package digest")
    with ZipFile(archive) as z:
        files = {p: hashlib.sha256(z.read(p)).hexdigest() for p in z.namelist() if not p.endswith("/")}
    installed = {"MML/" + k: h for k, h in hashes(lib / "MML").items()}
    check(installed == files, "Installed R package differs from the release archive")
    return dict(url=URL, publisher_checksums=URL.rsplit("/", 1)[0] + "/SHA256SUMS",
                sha256=ZIP_HASH, file_count=len(files), files=files, status="PASS")


def rcall(args, mode, out, *params):
    work = args.work
    env = os.environ.copy()
    for key in list(env):
        if key.startswith(("MML_", "R_")) or key in ("LANG", "LC_ALL", "LC_CTYPE"):
            env.pop(key)
    for keys, value in [(("R_LIBS", "R_LIBS_USER"), args.library),
                        (("R_USER", "HOME", "USERPROFILE"), work / "home"),
                        (("TMPDIR", "TMP", "TEMP"), work / "tmp"),
                        (("LOCALAPPDATA",), work / "home/Local"), (("APPDATA",), work / "home/Roaming"),
                        (("R_LIBS_SITE",), work / "home/site"), (("R_USER_CACHE_DIR",), work / "home/cache"),
                        (("R_USER_CONFIG_DIR",), work / "home/config"), (("R_USER_DATA_DIR",), work / "home/data")]:
        if value != args.library:
            value.mkdir(exist_ok=True, parents=True)
        env.update({name: value.as_posix() for name in keys})
    env.update(LANGUAGE="en", R_DEFAULT_DEVICE="pdf")
    out.mkdir(parents=True)
    logfile = work / "results/logs" / ("-".join(out.relative_to(work).parts) + ".log")
    t0 = perf_counter()
    print(now(), mode, out.relative_to(work), flush=True)
    cmd = [args.rscript, "--vanilla", ROOT / "scripts/enumerate.R", mode, out, *params]
    with logfile.open("xb") as stream:
        stream.write((now() + " start " + mode + "\n").encode())
        stream.flush()
        run = subprocess.run(list(map(str, cmd)), cwd=out, env=env, stdout=stream, stderr=subprocess.STDOUT)
        stream.write((now() + " exit " + str(run.returncode) + "\n").encode())
    if run.returncode:
        print(logfile.read_text(encoding="utf8", errors="replace"))
        run.check_returncode()
    return round(perf_counter() - t0, 4)


def prepare(args, key, dll):
    source = args.work / key / "graph"
    returned = args.work / key / "seurat"
    row = graphs.prepare(key, source, args.v3_home, args.har_zip)
    rcall(args, "graph", returned, dll, source)
    row.update(graphs.verify(source, returned))
    row["r_object_sha256"] = sha(returned / "object.rds")
    print(key, row["n"], row["edges"], "input", row["status"], flush=True)
    return row


def enumerate_r(args, key, domain, dll, row):
    source = args.work / key / "graph"
    returned = source.parent / "seurat"
    dest = source.parent / domain
    check(sha(returned / "object.rds") == row["r_object_sha256"], "Seurat object changed")
    check(graphs.verify(source, returned)["r_csr_sha256"] == row["csr_sha256"], "Graph changed")
    start = now()
    wall = rcall(args, "enumerate", dest, dll, source, returned, domain, args.workers)
    info = read(dest / "enumeration.json")
    matrix = np.fromfile(dest / "members.bin", dtype="<i4").reshape((info["partitions"], row["n"]))
    np.save(dest / "members.npy", matrix)
    print(key, domain, info["partitions"], info["intervals"], info["elapsed_s"], flush=True)
    return dict(key=key, domain=domain, start_utc=start, end_utc=now(), r_process_s=wall,
                workers=info["settings"]["workers"], **{k: v for k, v in info.items() if k != "settings"})


def smoke(args, dll):
    row = prepare(args, "smoke", dll)
    run = enumerate_r(args, "smoke", "halfline", dll, row)
    folder = args.work / "smoke/halfline"
    with (folder / "intervals.csv").open() as stream:
        left, right = list(csv.DictReader(stream))
    check(Fraction(left["upper"]) == Fraction(right["lower"]) == Fraction(105, 2)
          and left["upper_closed"] == "False" and right["lower_closed"] == "True"
          and left["lower"] == "0" and right["upper"] == "Inf", "Unexpected smoke intervals")
    m = np.load(folder / "members.npy", allow_pickle=False)
    check({len(np.unique(z)) for z in m} == {35, 105}, "Unexpected smoke cluster counts")
    from compare import load_path
    path = load_path(folder, row["n"], "halfline")
    check(not path.problems and len(path.runs) == 2 and len(path.entries) == 2, str(path.problems))
    print("Smoke PASS", flush=True)
    return dict(input=row, runtime=run, split=left["upper"], status="PASS")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("work", "rscript", "library", "release-zip", "v3-home", "har-zip"):
        parser.add_argument("--" + arg, type=lambda p: Path(p).resolve(),
                            required=arg not in ("v3-home", "har-zip"))
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--smoke-only", action="store_true")
    args = parser.parse_args()
    work = args.work
    results = work / "results"
    check(not work.exists(), "Use a fresh --work path to preserve previous runs")
    check(args.workers > 0, "Expected positive workers")
    (results / "logs").mkdir(parents=True)
    meta = dict(start_utc=now(), rscript=str(args.rscript), rscript_sha256=sha(args.rscript),
                ram_bytes=psutil.virtual_memory().total, cpu=platform.processor(),
                physical=psutil.cpu_count(logical=False), logical=psutil.cpu_count(),
                dependencies={n: importlib.metadata.version(n) for n in
                              ("numpy", "scipy", "pandas", "scikit-learn", "psutil")},
                tag=TAG, release_commit=RELEASE, python_source=B_SOURCE, v3_commit=B_ARCHIVE,
                v2_commit=A_ARCHIVE, workers=args.workers, threads=THREADS, os=platform.platform(),
                python=sys.version, python_executable=sys.executable,
                code={n: sha(ROOT / "scripts" / n) for n in ("execute.py", "graphs.py", "enumerate.R", "compare.py")},
                git_head=git("rev-parse", "HEAD").decode().strip(),
                git_status=git("status", "--short", "--branch").decode().splitlines())
    if sys.platform == "win32":
        import winreg
        with winreg.OpenKey(winreg.HKEY_LOCAL_MACHINE, r"HARDWARE\DESCRIPTION\System\CentralProcessor\0") as key:
            meta["cpu"] = winreg.QueryValueEx(key, "ProcessorNameString")[0].strip()
    check(git("rev-parse", TAG+"^{commit}").decode().strip() == RELEASE, "Unexpected release tag")
    manifest = V3 / "results/run_manifest.json"
    check(git("show", B_ARCHIVE + ":" + manifest.relative_to(REPO).as_posix()) == manifest.read_bytes(),
          "Unpinned V3 run manifest")
    meta["v3_run_manifest_sha256"] = sha(manifest)
    meta["release_zip"] = package(args.library, args.release_zip)
    rcall(args, "probe", work / "probe")
    meta["R"] = read(work / "probe/probe.json")
    dll = meta["R"]["dll_sha256"]
    check(dll == meta["release_zip"]["files"]["MML/libs/x64/MML.dll"] == sha(meta["R"]["dll"]),
          "Loaded DLL mismatch")
    shutil.copyfile(work / "probe/r_session_info.txt", results / "r_session_info.txt")
    save(work / "environment.json", meta)
    meta["smoke"] = smoke(args, dll)
    if args.smoke_only:
        return
    inputs = {key: prepare(args, key, dll) for key in KEYS}
    meta["inputs"] = inputs
    save(work / "preflight.json", meta)
    meta["timings"] = []
    for key in KEYS:
        for domain in DOMAINS:
            run = enumerate_r(args, key, domain, dll, inputs[key])
            meta["timings"].append(run)
            save(work / "progress.json", meta)
    meta["enumeration_end_utc"] = now()
    meta["outputs"] = {key: hashes(work / key) for key in KEYS}
    save(work / "complete.json", meta)


if __name__ == "__main__":
    main()

"""Capture the installed, loaded, versioned artifacts from an isolated interpreter."""
import hashlib
import importlib.metadata as metadata
import json
import os
import platform
import shutil
import subprocess
import sys
import winreg
from pathlib import Path

import mml_native
import psutil

def sha(path):
    with Path(path).open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()

cache=Path(os.environ["MML_CACHE"])
repo=Path(os.environ["MML_SOURCE"])
out=Path(os.environ["MML_RESULTS"])
out.mkdir(parents=True,exist_ok=True)
src=repo/"pending/python-compact"
def git(*args):
    return subprocess.check_output(["git","-c","safe.directory="+repo.as_posix(),"-C",str(repo),*args],text=True).strip()
cpu=winreg.QueryValueEx(winreg.OpenKey(winreg.HKEY_LOCAL_MACHINE,r"HARDWARE\DESCRIPTION\System\CentralProcessor\0"),"ProcessorNameString")[0].strip()
dll=Path(mml_native._lib._name)
module=Path(mml_native.__file__)
build=cache/"build/python-compact"
assert module.parent==Path(sys.prefix)/"Lib/site-packages" and dll.parent==module.parent
assert sha(module)==sha(src/"mml_native.py") and sha(dll)==sha(build/dll.name)
hashes={p.relative_to(src).as_posix():sha(p) for p in src.rglob("*") if p.is_file() and p.suffix in
        (".h",".inc",".cpp",".py",".txt") and "__pycache__" not in p.parts}
assert all(sha(build/k)==h for k,h in hashes.items())
archives={k:sha(cache/k) for k in ("winlibs.zip","boost.tar.bz2","uci-har.zip","UCI HAR Dataset.zip") if (cache/k).is_file()}
meta=dict(source_commit="fb96d0a29d23d68305b22c8b011fe0129a3cd66d",experiment_head_at_capture=git("rev-parse","HEAD"),
    remote_default="refs/heads/main",remote_default_sha_at_fetch="132050c50911e322aff86f955000203d4736a343",
    source_branch="origin/beta = origin/pending/mml-9048",python_source="pending/python-compact",
    compact_introduced="26e0b98bec8a07a4dc6f61256588ba1d1f2d7353",source_tree=git("rev-parse","fb96d0a:pending/python-compact"),
    url=git("remote","get-url","origin"),python=sys.version,executable=sys.executable,import_test_cwd=str(Path.cwd()),
    isolated_import=sys.flags.isolated,system=platform.platform(),cpu=cpu,cores=psutil.cpu_count(logical=False),
    logical_cpus=psutil.cpu_count(),ram_bytes=psutil.virtual_memory().total,free_bytes=shutil.disk_usage(cache).free,
    module=str(module),module_sha256=sha(module),backend=str(dll),backend_sha256=sha(dll),engine=mml_native._lib.mml_version().decode(),
    distribution="standalone source binding, no Python distribution version",compiler=str(cache/"mingw64/bin/g++.exe"),
    compiler_version=subprocess.check_output([str(cache/"mingw64/bin/g++.exe"),"--version"],text=True).splitlines()[0],
    boost="1.86.0",build_recipe="unmodified pending/python-compact/rebuild.py",source_hashes=hashes,archives_sha256=archives,
    dependencies={d.metadata["Name"]:d.version for d in metadata.distributions()},threads={k:os.environ.get(k) for k in
    ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","NUMEXPR_NUM_THREADS")},workers={"path":4,"point":1})
(out/"environment.json").write_text(json.dumps(meta,indent=2,ensure_ascii=False)+"\n",encoding="utf8")
print(meta["executable"],meta["module"],meta["backend_sha256"],meta["engine"],sep="\n")

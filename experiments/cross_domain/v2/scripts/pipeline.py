"""PowerShell-facing V2 runner. Stages can also be run separately."""
from datetime import datetime, timezone
from pathlib import Path
import os
import subprocess
import sys
import traceback
import platform
from importlib import metadata
from base import ROOT, REPO, V1, DATA, CFG, OUT, CACHE, old, native, psutil, perf_counter
from jobs import tasks,launch


def provenance():
    def git(*args):
        return subprocess.check_output(["git","-c","safe.directory="+REPO.as_posix(),"-C",str(REPO),*args],text=True).strip()
    src=git("rev-parse","HEAD:pending/python-compact")
    assert src==CFG["source_tree"]
    assert old.file_hash(Path(native.__file__))==old.file_hash(REPO/"pending/python-compact/mml_native.py")
    v1=old.read(DATA/"environment.json")
    for name in ("uci-har.zip","UCI HAR Dataset.zip"):
        if (old.CACHE/name).exists():
            assert old.file_hash(old.CACHE/name)==v1["archives_sha256"][name]
    return dict(head=git("rev-parse","HEAD"),source_tree=src,working_tree=git("status","--short","--branch").splitlines(),
                backend=native._lib.mml_version().decode(),python=sys.version,executable=sys.executable,
                library=native._lib._name,native_sha=old.file_hash(Path(native._lib._name)),
                module=native.__file__,system=platform.platform(),cpu=v1["cpu"],logical=psutil.cpu_count(),
                physical=psutil.cpu_count(logical=False),ram_bytes=psutil.virtual_memory().total,
                dependencies={d.metadata["Name"]:d.version for d in metadata.distributions()},
                threads={k:os.environ.get(k) for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS")},
                design_sha=old.file_hash(ROOT/"configs/design.json"),
                scripts={p.name:old.file_hash(p) for p in sorted((ROOT/"scripts").glob("*.py"))})


def regression():
    from check import pilot
    cmd=[sys.executable,"-m","pytest","-q","-p","no:cacheprovider","--rootdir",str(V1),"--confcutdir",str(V1),str(V1/"test_cross_domain.py")]
    with (OUT/"logs/regression.txt").open("w",encoding="utf8") as log:
        subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,check=True)
    pilot()


def main(target,job=None):
    if target=="plots":
        from figures import draw
        draw()
        return
    if target=="test":
        regression()
        return
    specs=tasks()
    if target=="job":
        if job not in specs:
            raise ValueError("Choose one of "+", ".join(specs))
        if launch(job):
            raise RuntimeError(job)
        return
    names=list(specs)
    if target=="p0":
        names=[n for n in names if "_seed" not in n and "stride2" not in n]
    if target in ("digits","har"):
        names=[n for n in names if specs[n][1].startswith(target)]
    keys=[k for k in names if specs[k][0]=="path"]
    if target not in ("blind","evaluate"):
        manifest=provenance()
        check=OUT/"run_manifest.json"
        if check.exists():
            prior=old.read(check)
            for field in ("scripts","design_sha","source_tree","native_sha","dependencies"):
                if prior[field]!=manifest[field]:
                    raise RuntimeError("Checkpoint inputs changed. Set -Results to a new directory.")
        manifest["start_utc"]=datetime.now(timezone.utc).isoformat()
        manifest["target"]=target
        manifest["tasks"]=names
        old.dump(OUT/"run_manifest.json",manifest)
        regression()
        failures=[n for n in names if launch(n)]
        if failures:
            raise RuntimeError("See task logs: "+", ".join(failures))
    if target!="evaluate":
        from blind import select
        for key in keys:
            select(key)
        old.dump(OUT/"blind/frozen.json",{k:old.file_hash(OUT/"blind"/k/"freeze.json") for k in keys})
    if target=="blind":
        return
    frozen=old.read(OUT/"blind/frozen.json")
    assert all(frozen[k]==old.file_hash(OUT/"blind"/k/"freeze.json") for k in keys)
    from evaluate import evaluate
    evaluate(keys)
    if target in ("all","p0","evaluate"):
        from figures import draw
        draw()


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Python assertions must be enabled for verification")
    start=perf_counter()
    target=sys.argv[1]
    try:
        main(target,sys.argv[2] if len(sys.argv)>2 else None)
        if target in ("all","p0","digits","har"):
            info=old.read(OUT/"run_manifest.json")
            info.update(finish_utc=datetime.now(timezone.utc).isoformat(),elapsed_s=perf_counter()-start)
            old.dump(OUT/"run_manifest.json",info)
    except Exception:
        with (OUT/"logs/errors.log").open("a",encoding="utf8") as log:
            traceback.print_exc(file=log)
        raise

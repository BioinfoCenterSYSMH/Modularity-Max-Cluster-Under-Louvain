"""Stage orchestration. Keep computational checkpoints separate from comparisons."""
from datetime import datetime, timezone
from importlib import metadata, util
from pathlib import Path
import hashlib
import json
import os
import platform
import subprocess
import sys
import traceback
import winreg
from zipfile import ZipFile

import sklearn
from base import HOME, CACHE, REPO, ROOT, OUT, REF, CFG, old, native, psutil
from point import BINARY, _verify_build
from jobs import tasks


def now():
    return datetime.now(timezone.utc).isoformat()


def git(*args):
    return subprocess.check_output(["git","-C",str(REPO),*args],text=True).strip()


def provenance():
    commit=CFG["source_commit"]
    assert git("rev-parse",commit)==commit
    assert not git("diff",commit,"--","python","MML/DESCRIPTION")
    assert git("merge-base","--is-ancestor",commit,"HEAD")==""
    tag="v0.3.1.9080"
    assert not git("diff",tag,commit,"--","python/native")
    past=old.read(REF/"v2/results/run_manifest.json")
    # Verify every archived baseline file against its Git blob, independent of checkout filters.
    prefix="experiments/cross_domain/"
    blobs=git("ls-tree","-r",CFG["reference"],prefix).splitlines()
    count=0
    for entry in blobs:
        meta,name=entry.split("\t",1)
        if not (name.startswith(prefix+"v2/") or name.startswith(prefix+"results/") or name==prefix+"common.py"):
            continue
        data=(REF/name[len(prefix):]).read_bytes()
        assert hashlib.sha1(f"blob {len(data)}\0".encode()+data).hexdigest()==meta.split()[-1], name
        count+=1
    assert count>150
    mod=Path(native.__file__).resolve()
    binary=mod.with_name("mml-worker.exe")
    assert util.find_spec("mml_native") is None
    assert not list((HOME/"venv").rglob("mml9044.dll"))
    wheel,=(HOME/"build").glob("mml_clustering*.whl")
    with ZipFile(wheel) as z:
        assert z.read("mml_clustering/mml-worker.exe")==binary.read_bytes()
    sources={}
    for f in (REPO/"python").rglob("*"):
        if not f.is_file() or f.suffix not in (".cpp",".h",".py",".toml"):
            continue
        if f.parent.name=="tests":
            continue
        rel=f.relative_to(REPO/"python")
        sources[str(rel)]=old.file_hash(f)
        assert sources[str(rel)]==old.file_hash(HOME/"build/python"/rel)
        if rel.parts[:2]==("src","mml_clustering"):
            assert sources[str(rel)]==old.file_hash(mod.parent/f.name)
    _verify_build()
    build=old.read(HOME/"build/point_build.json")
    assert build["commit"]==commit or git("rev-parse",build["commit"]+":python")==git("rev-parse",commit+":python")
    deps={d.metadata["Name"]:d.version for d in metadata.distributions()}
    assert native.__version__==deps["mml-clustering"]
    changes={n:[v,deps.get(n)] for n,v in past["dependencies"].items() if v!=deps.get(n)}
    assert not (set(changes)-{"pip"}), changes
    baseline=old.read(REF/"results/environment.json")
    inputs={}
    for name in ("uci-har.zip","UCI HAR Dataset.zip"):
        inputs[name]=old.file_hash(HOME/"data"/name)
        assert inputs[name]==baseline["archives_sha256"][name]
    digits=Path(sklearn.__file__).parent/"datasets/data/digits.csv.gz"
    inputs["digits.csv.gz"]=old.file_hash(digits)
    historical_digits=Path(os.environ["MML_V2_HOME"])/"venv/Lib/site-packages/sklearn/datasets/data/digits.csv.gz"
    if historical_digits.exists():
        assert inputs["digits.csv.gz"]==old.file_hash(historical_digits)
    with ZipFile(HOME/"data/UCI HAR Dataset.zip") as z:
        for f in ("test/X_test.txt","test/y_test.txt","test/subject_test.txt","train/subject_train.txt"):
            inputs[f]=hashlib.sha256(z.read("UCI HAR Dataset/"+f)).hexdigest()
    threads={k:os.environ[k] for k in past["threads"]}
    assert threads==past["threads"]
    with winreg.OpenKey(winreg.HKEY_LOCAL_MACHINE,r"HARDWARE\DESCRIPTION\System\CentralProcessor\0") as key:
        cpu=winreg.QueryValueEx(key,"ProcessorNameString")[0].strip()
    computational=["common.py","base.py","enumerate_paths.py","search.py","jobs.py","point.cpp","point.py"]
    identity=dict(commit=commit,design=old.file_hash(ROOT/"configs/design.json"),python=sys.version,
        dependencies=deps,threads=threads,inputs=inputs,worker=old.file_hash(binary),point=old.file_hash(BINARY),
        code={n:old.file_hash(ROOT/"scripts"/n) for n in computational},sources=sources)
    fingerprint=hashlib.sha256(json.dumps(identity,sort_keys=True).encode()).hexdigest()
    os.environ["MML_FINGERPRINT"]=fingerprint
    status=git("status","--short","--branch")
    return dict(start_utc=now(),fingerprint=fingerprint,identity=identity,configuration=CFG,
        git=dict(head=git("rev-parse","HEAD"),branch=git("branch","--show-current"),status=status,
            origin=git("remote","get-url","origin"),remote_main=git("rev-parse","origin/main"),
            python_tree=git("rev-parse",commit+":python"),native_tree=git("rev-parse",commit+":python/native"),
            release_tag=tag,release_commit=git("rev-list","-n","1",tag),release_native_identical=True,
            r_description_version=next(l.split()[1] for l in (REPO/"MML/DESCRIPTION").read_text(encoding="utf8").splitlines() if l.startswith("Version:"))),
        historical=dict(archive=CFG["reference"],archived_blobs_checked=count,run_head=past["head"],
            backend=past["backend"],library_sha256=past["native_sha"],compact_tree=past["source_tree"],
            dependencies_changed=changes,local_evidence=os.environ["MML_V2_HOME"],
            digits_file_compared=historical_digits.exists()),
        environment=dict(executable=sys.executable,system=platform.platform(),cpu=cpu,
            physical=psutil.cpu_count(False),logical=psutil.cpu_count(),ram_bytes=psutil.virtual_memory().total),
        distribution=dict(name="mml-clustering",version=native.__version__,module=str(mod),binary=str(binary),
            source="local build from pinned python/ via setup.py",wheel=str(wheel),wheel_sha256=old.file_hash(wheel),
            legacy_import_available=False,point_adapter=build),
        cache=str(CACHE),output=str(OUT),stages=[])


def launch(stage):
    manifest=OUT/"run_manifest.json"
    current=provenance()
    if manifest.exists():
        run=old.read(manifest)
        assert run["fingerprint"]==current["fingerprint"],"Use a clean V3 home for a changed computation"
    else:
        assert not list(CACHE.iterdir()) and not list((OUT/"paths").iterdir())
        run=current
    event=dict(stage=stage,start_utc=now(),git_status=current["git"]["status"],
               git_head=current["git"]["head"],status="running")
    run["stages"].append(event)
    old.dump(manifest,run)
    try:
        if stage=="smoke":
            subprocess.run([sys.executable,str(ROOT/"tests/smoke.py")],check=True)
        else:
            assert any(e["stage"]=="smoke" and e["status"]=="PASS" for e in run["stages"])
            if stage in ("primary","sensitivity"):
                jobs=list(tasks())
                if stage=="sensitivity":
                    assert (OUT/"primary/regression_summary.csv").exists()
                    assert any(e["stage"]=="validate-primary" and e["status"]=="PASS" for e in run["stages"])
                args=jobs[:4] if stage=="primary" else jobs[4:]
                subprocess.run([sys.executable,"-u",str(ROOT/"scripts/jobs.py"),*args],check=True)
            else:
                from finish import finish
                finish(stage,run)
        event["status"]="PASS"
    except BaseException:
        event["status"]="FAIL"
        event["traceback"]=traceback.format_exc()
        raise
    finally:
        event["end_utc"]=now()
        event["wall_s"]=(datetime.fromisoformat(event["end_utc"])-datetime.fromisoformat(event["start_utc"])).total_seconds()
        run["updated_utc"]=event["end_utc"]
        old.dump(manifest,run)
        print(stage,event["status"],event["wall_s"],flush=True)


if __name__=="__main__":
    for stage in sys.argv[1:]:
        launch(stage)

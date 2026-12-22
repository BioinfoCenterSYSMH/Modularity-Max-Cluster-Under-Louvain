"""Freeze choices, evaluate, and only then join V3 to the historical evidence."""
from datetime import datetime, timezone
import json
import shutil
import subprocess
import sys
from pathlib import Path

from base import OUT, ROOT, HOME, REF, CACHE, CFG, old, pd, save, csv
from jobs import tasks


def timestamp():
    return datetime.now(timezone.utc).isoformat()


def sign(keys, run):
    from blind import select
    frozen={}
    for key in keys:
        assert old.read(OUT/"paths"/key/"manifest.json")["fingerprint"]==run["fingerprint"]
        select(key)
        frozen[key]=old.file_hash(OUT/"blind"/key/"freeze.json")
    old.dump(OUT/"blind/frozen.json",frozen)
    return dict(utc=timestamp(),sha256=old.file_hash(OUT/"blind/frozen.json"),keys=keys)


def annotate(keys,run):
    from evaluate import evaluate
    event=run["stages"][-1]
    event["freeze"]=sign(keys,run)
    print("Blind selection frozen",event["freeze"]["sha256"],flush=True)
    old.dump(OUT/"run_manifest.json",run)
    event["evaluation_started"]=timestamp()
    evaluate(keys)
    event["evaluation_finished"]=timestamp()


def figures():
    from figures import draw
    from check import pilot
    pilot()
    draw()
    subprocess.run([sys.executable,str(ROOT/"tests/verify_delivery.py")],check=True)
    evidence=[]
    for f in sorted((OUT/"figures").iterdir()):
        other=REF/"v2/results/figures"/f.name
        evidence.append(dict(file=f.name,v2_sha256=old.file_hash(other),v3_sha256=old.file_hash(f),
                             identical_bytes=other.read_bytes()==f.read_bytes()))
    save(pd.DataFrame(evidence),OUT/"figure_files.csv")


def extra_checks(primary):
    # Keep absence of the historical artifacts visible even when equivalent
    # scientific objects can be reconstructed from authenticated memberships.
    out=[]
    def add(level,check,scope,status,details):
        out.append(dict(level=level,check=check,scope=scope,status=status,details=details))
    for case in CFG["cohorts"]:
        key=case+"_k20"
        spec=old.read(OUT/"paths"/key/"manifest.json")
        baseline=old.read(REF/"v2/results/paths"/key/"manifest.json")
        for domain in ("unique","intervals"):
            a,b=baseline["window"][domain],spec["window"][domain]
            add(2 if domain=="unique" else 3,"Independent window "+domain,key,
                "PASS" if a==b else "FAIL",f"V2={a}, V3={b}")
        add(3,"Standalone V2 window raw rows",key,"NOT VERIFIED",
            "No separate V2 window matrix or interval CSV. Semantic comparison uses the clipped full path.")
    add(4,"Standalone V2 confusion tables beyond panel c","primary","NOT VERIFIED",
        "Only panel c was directly archived in V2. See separate member reconstructions and V1 tables.")
    if not primary:
        add(4,"Final submission files","manuscript and Supplementary Data 1","NOT VERIFIED",
            "No submission files supplied for a cell-by-cell comparison. V2 tables and panel sources checked separately.")
        add(4,"Winner and numerical cross-checks","all","PASS",
            "verify_delivery and pilot completed with original absolute tolerances.")
    return out


def audit(keys,run,primary):
    import compare_paths, compare_science
    checks=compare_paths.compare(keys)
    checks+=compare_science.compare(keys)
    checks+=extra_checks(primary)
    df=pd.DataFrame(checks)
    save(df,OUT/"regression_summary.csv")
    counts=df.status.value_counts().to_dict()
    print("Regression",counts,flush=True)
    run["stages"][-1]["checks"]=counts
    if "FAIL" in counts:
        print(df[df.status=="FAIL"].to_string(index=False),flush=True)
    # Save snapshots before a subsequent full export or retry.
    folder=OUT/("primary" if primary else "final")
    if folder.exists():
        folder=OUT/"logs"/("audit_"+datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ"))
    folder.mkdir(parents=True)
    for file in [*OUT.glob("*.csv"),OUT/"blind/frozen.json"]:
        shutil.copy2(file,folder/file.name)
    if "FAIL" in counts:
        raise ValueError("Scientific differences preserved for diagnosis")


def inventory(run,keys):
    run["distribution"]["build_environment"]=(HOME/"build/builder.txt").read_text().strip()
    run["distribution"]["build_recipe"]="python/setup.py via pip wheel --no-index --no-build-isolation --no-deps"
    offline=HOME/"build/dependencies.json"
    if offline.exists():
        run["environment"]["offline_non_mml_packages"]=old.read(offline)
    flags=run["distribution"]["point_adapter"]["arguments"]
    boost=next(Path(arg)/"boost/version.hpp" for arg in flags if (Path(arg)/"boost/version.hpp").is_file())
    run["environment"]["boost_version_header"]=next(
        line.strip() for line in boost.read_text().splitlines() if line.startswith("#define BOOST_LIB_VERSION"))
    run["environment"]["boost_version_header_sha256"]=old.file_hash(boost)
    run["paths"]={}
    for key in keys:
        spec=old.read(OUT/"paths"/key/"manifest.json")
        run["paths"][key]={name:spec[name] for name in (
            "graph","seed","graph_seconds","wall_s","score_seconds","matrix_sha256",
            "unique","intervals","eligible","isolated_intervals","point_checks","cache_files")}
        run["paths"][key]["settings"]={k:v for k,v in spec["settings"].items() if k!="vertex_order"}
        if "window" in spec:
            w=spec["window"]
            run["paths"][key]["window"]={k:v for k,v in w.items() if k!="settings"}
        run["paths"][key]["manifest_sha256"]=old.file_hash(OUT/"paths"/key/"manifest.json")
    run["policies"]={p.stem:old.read(p) for p in sorted((OUT/"queries").glob("*.json"))}
    run["task_logs"]={p.stem:[json.loads(line) for line in p.read_text().splitlines()]
                      for p in sorted((OUT/"logs").glob("*.jsonl")) if p.stem in tasks()}
    run["analysis_code_sha256"]={f.relative_to(ROOT).as_posix():old.file_hash(f)
        for folder in ("scripts","tests","configs","") for f in sorted((ROOT/folder).glob("*"))
        if f.is_file() and f.suffix in (".py",".ps1",".cpp",".json",".txt")}
    run["distribution"]["native_algorithm"]=next(iter(run["paths"].values()))["settings"]["algorithm"]
    run["reference_path_hashes"]={key:old.read(REF/"v2/results/paths"/key/"manifest.json")["matrix_sha256"]
                                  for key in keys}
    run["science_outputs_sha256"]={file.relative_to(OUT).as_posix():old.file_hash(file)
        for group in ("*.csv","tables/*.csv","figure_source_data/*.csv","figures/*","posthoc/*.csv",
                      "blind/*/*.csv","blind/*/*.json","blind/*.json","queries/*.csv")
        for file in sorted(OUT.glob(group))}


def finish(stage,run):
    assert stage in ("validate-primary","validate-all","recheck"),stage
    primary=stage=="validate-primary"
    keys=[name for name,task in tasks().items() if task[0]=="path"]
    if primary:
        keys=keys[:2]
    if stage!="recheck":
        annotate(keys,run)
        if not primary:
            figures()
    else:
        # Resume from V3 checkpoints only. A recheck cannot replace the original timings.
        before=dict(run["science_outputs_sha256"])
        for name,digest in before.items():
            assert old.file_hash(OUT/name)==digest,name
        subprocess.run([sys.executable,str(ROOT/"tests/verify_delivery.py")],check=True)
    audit(keys,run,primary)
    inventory(run,keys)
    if stage=="recheck":
        assert run["science_outputs_sha256"]==before

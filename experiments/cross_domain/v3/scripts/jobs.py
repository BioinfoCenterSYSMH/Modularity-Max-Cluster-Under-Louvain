import argparse
import os
from concurrent.futures import ThreadPoolExecutor
import json
import subprocess
import sys
import time
from datetime import datetime, timezone
from base import CFG, OUT, CACHE, ROOT, PROC, old, psutil, case_id


def tasks():
    result={}
    for case in CFG["cohorts"]:
        result["search_"+case]=["search",case]
    for k in (20,10,30):
        for case in CFG["cohorts"]:
            result[case_id(case,k)]=["path",case,str(k),"0"]
    result[case_id("har_stride2",20)]=["path","har_stride2","20","0"]
    for seed in CFG["seeds"]:
        for case in CFG["cohorts"]:
            result[case_id(case,20,seed)]=["path",case,"20",str(seed)]
    return result


def execute(name):
    task=tasks()[name]
    if task[0]=="search":
        from search import run_search
        run_search(task[1])
    else:
        from enumerate_paths import build
        build(task[1],int(task[2]),int(task[3]))


def launch(name):
    for attempt in (1,2):
        if not attempt_once(name,attempt):
            return 0
    return 1


def attempt_once(name,attempt):
    log=OUT/"logs"/(name+".log")
    status=log.with_suffix(".json")
    runinfo=dict(task=name,attempt=attempt,start=datetime.now(timezone.utc).isoformat(),status="running")
    previous=old.read(status) if status.exists() else {}
    start=time.monotonic()
    peak=0
    with log.open("a",encoding="utf8") as file:
        child=subprocess.Popen([sys.executable,"-u",__file__,"--worker",name],stdout=file,stderr=subprocess.STDOUT)
        parent=psutil.Process(child.pid)
        while child.poll() is None:
            try:
                tree=[parent,*parent.children(recursive=True)]
                rss=sum(p.memory_info().rss for p in tree)
                peak=max(peak,rss)
                if peak>CFG["ram_limit_gib"]*2**30/CFG["parallel_paths"]:
                    for p in reversed(tree):
                        p.kill()
                    runinfo["error"]="memory guard"
                    break
            except (psutil.NoSuchProcess,psutil.AccessDenied):
                pass
            time.sleep(.2)
        code=child.wait()
    runinfo.update(end=datetime.now(timezone.utc).isoformat(),wall_s=time.monotonic()-start,peak_tree_mib=peak/2**20,exit=code,status="failed" if code else "ok")
    with (OUT/"logs"/(name+".jsonl")).open("a",encoding="utf8") as f:
        f.write(json.dumps(runinfo)+"\n")
    if code:
        with (OUT/"logs/errors.log").open("a",encoding="utf8") as f:
            f.write(json.dumps(runinfo)+"\n"+log.read_text(encoding="utf8")[-1600:]+"\n")
    if not (previous.get("status")=="ok" and not code and runinfo["wall_s"]<previous["wall_s"]):
        old.dump(status,runinfo)
    print(name,runinfo["status"],round(runinfo["wall_s"],1),flush=True)
    return code


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("names",nargs="*")
    parser.add_argument("--worker")
    args=parser.parse_args()
    if args.worker:
        execute(args.worker)
    else:
        assert os.environ["MML_FINGERPRINT"]
        names=args.names or list(tasks())
        with ThreadPoolExecutor(max_workers=CFG["parallel_paths"]) as pool:
            failures=[name for name,code in zip(names,pool.map(launch,names)) if code]
        if failures:
            raise SystemExit("Failed tasks: "+", ".join(failures))

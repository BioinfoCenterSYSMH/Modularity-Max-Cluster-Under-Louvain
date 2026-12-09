"""Monitor per-cohort processes, including the compact DLL's worker threads."""
import argparse
import os
import subprocess
import sys
import time
from pathlib import Path
for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[key]="1"
import psutil
from common import CACHE, CASES, HERE, RESULT, dump


def monitor(case):
    folder=RESULT/case
    folder.mkdir(parents=True,exist_ok=True)
    tmp=CACHE/"scratch"/case
    tmp.mkdir(parents=True,exist_ok=True)
    env=dict(os.environ,TEMP=str(tmp),TMP=str(tmp),PYTHONUTF8="1")
    start=time.perf_counter()
    peak=kernel_peak=disk_peak=child_peak=0
    reason=""
    with (folder/"run.log").open("w",encoding="utf8") as log:
        proc=subprocess.Popen([sys.executable,"-u",str(HERE/"experiment.py"),case],
                              env=env,stdout=log,stderr=subprocess.STDOUT)
        parent=psutil.Process(proc.pid)
        while proc.poll() is None:
            try:
                tree=[parent,*parent.children(recursive=True)]
                child_peak=max(child_peak,len(tree)-1)
                rss=sum(p.memory_info().rss for p in tree)
                # On Windows the venv redirector can be the parent of the actual interpreter.
                wp=max(getattr(p.memory_info(),"peak_wset",0) for p in tree)
                disk=sum(p.stat().st_size for p in tmp.rglob("*") if p.is_file())
                peak=max(peak,rss)
                disk_peak=max(disk_peak,disk)
                kernel_peak=max(kernel_peak,wp)
                if rss>12*2**30 or disk>8*2**30 or time.perf_counter()-start>3600:
                    reason="cohort time, RSS or temporary storage budget exceeded"
                    for p in reversed(tree):
                        p.kill()
                    break
            except (psutil.NoSuchProcess,FileNotFoundError):
                pass
            time.sleep(.25)
        code=proc.wait()
    dump(folder/"resources.json",dict(returncode=code,wall_s=time.perf_counter()-start,peak_sampled_tree_rss_bytes=peak,
         largest_process_peak_working_set_bytes=kernel_peak,peak_scratch_bytes=disk_peak,peak_child_count=child_peak,
         sample_period_s=.25,scratch=str(tmp),reason=reason))
    if code:
        raise SystemExit((folder/"run.log").read_text(encoding="utf8")[-6000:])


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("target",choices=["all","digits","har","har_stride2","plots"])
    args=parser.parse_args()
    if args.target=="plots":
        from figures import draw
        draw()
    else:
        cases=CASES if args.target=="all" else (("har","har_stride2") if args.target=="har" else (args.target,))
        for case in cases:
            print(case,flush=True)
            monitor(case)
            from audit import audit
            audit(case)

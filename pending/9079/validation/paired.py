"""A (9078 complete), B (9079 complete), C (9079 final only), one start."""
from pathlib import Path
import subprocess
import os
import psutil

proc = psutil.Process()
proc.cpu_affinity([int(os.environ.get("MML_CPU", proc.cpu_affinity()[0]))])
proc.nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
os.chdir(Path(__file__).resolve().parent.parent)
os.environ.update(LC_ALL="C", OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
for i,arm in enumerate("BCCBA",1):
    tag = f"repeat-{i}-{arm}"
    trial = [os.environ.get("RSCRIPT","Rscript"),"--vanilla","validation/compare.R",
             "old" if arm=="A" else "new","Inf","101","brief" if arm=="C" else "raw",tag,"1","extra"]
    print(tag,flush=True)
    with open("validation/"+tag+".log","x") as log:
        subprocess.run(trial,stdout=log,stderr=subprocess.STDOUT,check=True)

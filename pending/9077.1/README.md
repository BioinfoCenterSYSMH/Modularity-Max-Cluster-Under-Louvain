# MML 9077 supports restart with a new worker count

[中文](README.zh-CN.md) · [R source package](downloads/MML_0.3.1.9077.1.tar.gz) · [Windows package](downloads/MML_0.3.1.9077.1.zip)

Package version **0.3.1.9077.1** combines 9077 deep-branch scheduling with the checkpoint interface tested in 9074. For Simple Louvain, set `checkpoint_dir` to save completed resolution intervals and their checksums. Calls without this argument retain the in-memory path.

```r
library(MML)
ck <- "ozel-checkpoints"
out <- EnumerateLouvain(obj, graph="RNA_snn", k=30L, workers=10L,
                        max_clusters=Inf, r_max=Inf,
                        checkpoint_dir=ck, checkpoint_parts=512L)
```

Start a fresh run in a new directory on persistent storage. A separate R session can inspect the saved work and request a pause. The writer finishes its current interval before stopping.

```r
s <- MMLCheckpointStatus(ck)
c(saved=s$committed, planned=s$planned)
MMLPause(ck)
```

After the writer exits, start a new R session with the desired CPU allocation. For example, after obtaining sixteen cores, run

```r
path <- MMLResume(ck, workers=16L)
```

Resume retains all committed intervals. A hard process interruption during enumeration costs the current unfinished interval. If interrupted during final assembly, MML can assemble the saved intervals again. Intervals differ in cost, so the saved fraction measures durable coverage by interval count. Allow disk space for the saved intervals and memory for the final result. To attach results to the original Seurat object, repeat `EnumerateLouvain()` with the same input, settings and directory. A lock gives one process write access at a time.

**Validation.** A 1,000-cell run started with one worker. After a pause and, in a separate run, a forced process exit, ten workers resumed enumeration. The hashes and modification times of committed intervals stayed unchanged. Both runs reproduced all four reference tables, with 2,796 partitions and 2,882 intervals. On all 44,256 Özel cells, a separate test started with one worker over resolutions 350 to 350.02 and resumed with four. All six partitions matched the reference in every cell assignment, exact endpoint and closure, modularity score and recommendation. [Local validation](validation/LOCAL-ACCEPTED.json)

The earlier 9062 process had no such checkpoints. A new run may import independently completed intervals after verifying input identity, cell order and exact boundaries. Work that existed only in the old process memory cannot be imported.

# MML 0.3.1.9074 adds restartable Simple enumeration

This engineering candidate preserves the 9062 move and scoring rules. The default call continues to use the in-memory engine. Supply a checkpoint directory to commit completed resolution intervals to disk. Only the current tile needs to be repeated after a process failure. The worker count can change on restart. Allocate the matching physical cores with your scheduler.

```r
res <- EnumerateLouvain(obj, graph="RNA_snn", k=20L, max_clusters=Inf,
                        workers=4L, checkpoint_dir="run-checkpoints", checkpoint_parts=64L)
# In another R session during enumeration
MMLCheckpointStatus("run-checkpoints")
MMLPause("run-checkpoints")
# After the writer has stopped and the new CPU allocation is available
path <- MMLResume("run-checkpoints", workers=10L)
```

To attach the result to the Seurat object, repeat the initial call with the same graph, axis, parameters and directory. A paused initiating call returns a status object, so retain the original input object separately. The low-level MMLCheckpointStart function accepts the frozen encoded graph directly and supports a lower bound. Each completed tile has an input identity, exact boundaries and a SHA-256 checksum. The writer uses a process lock and publishes a finished tile by renaming a directory on the same filesystem. Use private, trusted storage with working locks and atomic renames. Allow room for all tiles and for the complete result in memory during final assembly. Tile counts measure saved work units. Tile costs vary. Final assembly can be repeated after interruption.

The Frozen NormalFibro 1,000-cell test included a hard process kill, a cooperative pause and restart in a fresh process. The resumed run used ten native workers after starting with one. All four output tables matched the reference across 2,796 partitions and 2,882 intervals. An independent 44,256-cell Özel window reproduced all six partitions and all four tables after a one-to-four worker restart. The earlier 9062 binary retains its original in-memory pool. Older runs can contribute separately verified, fully completed intervals. Telemetry counts alone contain insufficient information to reconstruct an interrupted historical process. Seurat-engine checkpointing is outside the scope of this candidate.

### Installation

```r
remotes::install_github("BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain",
  ref = "pending/mml-9048", subdir = "pending/9074/MML", upgrade = "never")
stopifnot(as.character(utils::packageVersion("MML")) == "0.3.1.9074")
```

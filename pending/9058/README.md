# MML 0.3.1.9058 engineering build

**English** · [简体中文](README.zh-CN.md)

### Changes since 9052

The [R package](MML/) updates the Simple engine. Each branch allocates its cache of neighbouring groups as it visits nodes. Branches that reach the same ordered partition can reuse the first contracted graph after an exact check. When a sequence of nodes is guaranteed to stay in its current groups over the entire resolution interval, the engine skips their individual checks.

### Validation

On the 1,000-cell reference graph, 1, 2, 4, 10 and 16 workers each recovered all 2,796 partitions and 2,882 intervals. Cell memberships, exact boundaries, classical modularity scores and recommendations matched the frozen reference. The source package passed R CMD check on Windows with R 4.6.0.

On the 44,256-cell Özel graph, one core processed the same 192 branch endpoints after the first in 34.08 seconds, down from 50.45 seconds for 9052. All 193 endpoints and the memberships of all 42,810 cells in the largest component matched. Ten cores enumerated the complete [0, 0.5] interval in 21.13 seconds, down from 26.16 seconds, with the same 55 partitions and 57 intervals. Each mean covers two runs per version. A separate single-core comparison on [350, 350.02] gave similar times of 15.43 and 15.30 seconds. The full-domain runtime remains to be measured.

### Installation

Use a separate R library to keep your current version. Installation from source requires a C++17 toolchain.

```r
remotes::install_github(
  "BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain",
  ref = "pending/mml-9048", subdir = "pending/9058/MML", upgrade = "never"
)
stopifnot(as.character(utils::packageVersion("MML")) == "0.3.1.9058")
```

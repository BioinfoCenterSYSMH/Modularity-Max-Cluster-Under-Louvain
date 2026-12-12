# MML 0.3.1.9078 speeds up the Seurat Louvain resolution search

[简体中文](README.zh-CN.md) · [Windows package for R 4.6](downloads/MML_0.3.1.9078.zip) · [R source package](downloads/MML_0.3.1.9078.tar.gz)

When a cell chooses a group, several other groups can exchange places in the ranking while the winning group stays the same. This beta calculates the first resolution at which another group can catch the winner. It can also reuse a complete random start, including its final partition and outgoing random state, over the interval where every decision in that start is certified. Both improvements apply to the exact Seurat Louvain engine, including its multilevel-refinement option.

## Running the candidate

Install the downloaded package from a fresh R session with the MML dependencies available. The example uses a Seurat object named `obj` whose SNN was built with 20 nearest neighbors.

```r
install.packages("MML_0.3.1.9078.zip", repos = NULL, type = "win.binary")
library(MML)
obj <- EnumerateLouvain(
  obj, graph = "RNA_snn", k = 20L, weights = "jaccard",
  louvain_engine = "seurat", r_max = "1/10", max_clusters = Inf,
  workers = 1L,
  seurat.control = list(algorithm = 1L, n.start = 10L, n.iter = 10L,
                        random.seed = 0L, resolution = "1/20")
)
result <- MMLResults(obj)
result$intervals
```

This call enumerates the full interval from 0 to 0.1 and additionally looks up the partition at 0.05. Set `algorithm = 2L` for Louvain with multilevel refinement. An interval worker reuses a start only when its index, incoming random state and resolution satisfy the certificate. It compares the final scores of the starts even when they are all reused. The scores can cross inside an interval. The derivation covers ties and partitions attained only at a single resolution. [Mathematical derivation](PROOF.md)

## Timings and agreement

Single-worker wall times on Windows 10 x64, R 4.6.0 and Seurat 5.5.0 include the complete public enumeration and result access. Each version ran twice in alternating order (old, new, new, old) in fresh R processes on the same graph. The last column gives the mean peak working set of the full R process up to return, including loaded dependencies.

| Data | Cells | Resolution range | Partitions / intervals | 9077.1 mean | 9078 mean | Speedup | Peak MiB, old → new |
|---|---:|---|---:|---:|---:|---:|---:|
| Chung | 317 | [0, 0.1] | 7 / 7 | 29.65 s | 0.375 s | 79.1× | 435.3 → 435.5 |
| Organoid | 320 | [0, 0.05] | 2 / 2 | 35.16 s | 0.30 s | 117.2× | 435.8 → 435.8 |

On a third graph (405 cells, NK comparison), a single run of each version through 0.785 took 700.02 and 18.94 seconds, respectively (37.0×). Both produced three partitions across three intervals. All 405 cell assignments at 0.785 also matched the frozen native Seurat result. The full-process peaks were 466.7 and 467.7 MiB. Low-priority regression tests shared the machine during this supplementary comparison.

The versions returned identical cell memberships, exact interval boundaries and their inclusion, scores, recommendation, raw optimizer results and resolution queries. The two-worker Chung runs also reproduced the one-worker outputs. Over the narrower Chung reference interval [0.01, 0.1], all six intervals and their memberships matched the frozen reference. At 0.05 both versions returned four groups (adjusted Rand index 0.37894 against the annotations).

In an independent organoid run spanning [0, 4], 9078 found 308 partitions across 434 intervals in 151.14 seconds. Of 401 native Seurat queries, 400 agreed. At 3.81 the old and new exact optimizers both gave P260, while native double-precision Seurat gave P258. The difference was already present before singleton grouping. The old optimizer independently reproduced all 320 memberships of P238 throughout its open interval from approximately 3.754507 to 3.757646, and the distinct partitions P237 and P239 at its endpoints. The speedups in the table describe the two measured intervals.

Small-graph tests covered 48 configurations across both Louvain algorithms and both modularity functions, using one and two workers. The Simple engine reproduced the frozen 1,000-cell reference with both one and four workers (2,796 partitions, 2,882 intervals). The Windows source package passed `R CMD check --no-manual --no-build-vignettes`, including all 11 test scripts. The machine-readable report also includes the NK comparison through resolution 0.785, per-run settings, timings, memory and output digests. [Validation report](validation/benchmark-summary.json) · [Package check](validation/00check.log) · [File hashes](SHA256.json)

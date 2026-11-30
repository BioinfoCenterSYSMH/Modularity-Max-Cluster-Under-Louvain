# MML Beta 10 · Exact Louvain and Leiden resolution paths

English · [简体中文](README.zh-CN.md)

**We recommend Beta 10 (prerelease), R package `SUNLouvainPath` 0.3.1.9010.** This version fixes two precision bugs in automatic edge-weight conversion and speeds up the default Simple Louvain search. In a full-path benchmark on the same 1,000-cell graph, Beta 5 took 215.05 seconds in its historical run. Beta 10 took 12.58 seconds at the median of three runs. [Windows binary](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/download/v0.3.1.9010-beta.10/SUNLouvainPath_0.3.1.9010.zip) · [R source package](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/download/v0.3.1.9010-beta.10/SUNLouvainPath_0.3.1.9010.tar.gz) · [Release and checksums](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/tag/v0.3.1.9010-beta.10)

On a fixed Seurat shared nearest-neighbor graph, MML enumerates the partitions a specified clustering algorithm can produce as resolution varies. It reports exact interval boundaries, including partitions attained only at a single resolution. The score table gives classical Newman–Girvan modularity for every retained partition and identifies all ties for the maximum. [Package guide and engine options](SUNLouvainPath/README.md#english)

## Install and run

Download one of the packages above, then start R in the download directory. The Windows x64 binary was built with R 4.6.0. Install the runtime dependencies if needed.

```r
install.packages(c("Matrix", "parallelly", "Rcpp", "SeuratObject", "withr"))
install.packages("SUNLouvainPath_0.3.1.9010.zip", repos = NULL, type = "win.binary")
```

For a source installation, use R 4.2 or later, a C++17 compiler and compatible dependency versions. On Windows, use the Rtools version matching your R installation. Run the following in place of the binary installation command.

```r
install.packages("BH")
install.packages("SUNLouvainPath_0.3.1.9010.tar.gz", repos = NULL, type = "source")
```

Start with the ten-cell example. For your own Seurat object, pass the name of its SNN graph. In this example `20L` is the neighbor count used to construct the graph. Omit `k` if that count is unknown.

```r
library(SUNLouvainPath)
ten <- VerifyLouvainExample("ten_cells")

obj <- EnumerateLouvain(obj, graph = "RNA_snn", k = 20L)
out <- SeuratObject::Tool(obj, slot = "SUNLouvainPath")
head(out$intervals)
out$recommendation
out$settings$auto_weights
```

The default Simple engine retains partitions with up to 101 clusters. Set `max_clusters = Inf, r_max = Inf` to obtain every cluster count across all nonnegative resolutions. To follow Seurat 5.5 with exact arithmetic, choose `louvain_engine = "seurat"` and set `seurat.control$algorithm` to 1 (Louvain), 2 (Louvain with multilevel refinement) or 4 (the default RBConfiguration Leiden route). The package guide includes examples and explains boundary differences from native floating-point implementations. [Engine guide](SUNLouvainPath/README.md#seurat-55-louvain-1)

## What changed in Beta 10

When an edge weight exceeds one, MML rescales all off-diagonal weights by the same maximum. It now compares the exact ratio to each relevant Jaccard midpoint. When choosing an approximate table, it compares the largest absolute error for each candidate table exactly. A tie between entries goes to the smaller overlap count, and a tie between tables goes to the smaller `k`. Inspect `out$settings$auto_weights` for the selected table and measured error. [Projection checks](validation/projection-oracle.txt)

Three interleaved runs per version on the frozen 1,000-cell graph gave medians of 15.00 seconds for Beta 9 and 12.58 seconds for Beta 10, a 16.1% reduction. All nine runs, including an intermediate build, matched the frozen reference for 2,796 partitions, 2,882 intervals, their endpoints, modularity scores and tied recommendations. Most of the elapsed-time gain came from scoring with compact adjacency lists. [Benchmark conditions and historical timing](validation/README.md)

## Proofs and validation

For fixed Jaccard dictionary cap `K`, Lean proves completeness and a `C(K)n^14` arithmetic-operation bound for the deterministic Simple reference enumerator on the encoded graph. The separate Leiden model has an `O(n^21)` candidate-score-entry bound for a fixed number of outer iterations. Production R/C++ behavior is checked separately with package tests, exact projection comparisons and reference examples. [Download the Lean bundle](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/download/v0.3.1.9010-beta.10/MML_Beta10_Lean.zip) · [Build the proofs](proofs/README.md) · [Validation records](validation/README.md)

[Browse the tagged source](SUNLouvainPath/) · [Archived beta releases](archive/beta-releases/README.md)

# MML 0.3.1.9079 applies the cluster limit after singleton handling

[简体中文](README.zh-CN.md) · [Windows package for R 4.6 x64](downloads/MML_0.3.1.9079.zip) · [R source package](downloads/MML_0.3.1.9079.tar.gz) · [Proof](PROOF.md) · [Checksums](SHA256.json)

To find every partition with at most 101 clusters, leave the resolution range open. The Seurat Louvain engine counts clusters after handling groups that contain just one cell. On a 406-cell PBMC3k graph, the optimizer found 162 clusters at resolution 8. Of these, 106 contained one cell each. Reassigning those cells left 56 clusters, so this partition qualifies.

## Search the full resolution range

The example uses a Seurat object named `obj` with a Jaccard SNN built using 20 neighbors. Run it from a fresh R session with the dependencies installed and the downloaded ZIP in the working directory.

```r
install.packages("MML_0.3.1.9079.zip", repos = NULL, type = "win.binary")
library(MML)
out <- EnumerateLouvain(
  obj, graph = "RNA_snn", k = 20L, weights = "jaccard",
  workers = 1L, split_points = numeric(), r_max = Inf, max_clusters = 101L,
  louvain_engine = "seurat",
  seurat.control = list(algorithm = 1L, keep.raw = FALSE,
                        modularity.fxn = 1L, group.singletons = TRUE,
                        n.start = 10L, n.iter = 10L, random.seed = 0L,
                        resolution = 0.8)
)
fit <- MMLResults(out)
fit$intervals
fit$queries
fit$settings$search_plan$certified_exclusions
```

With objective 1, `r_max = Inf` searches every nonnegative resolution. The query at 0.8 gives an additional lookup. Objective 2 uses Seurat's range through 1. Select `algorithm = 2L` to add multilevel refinement. Both Louvain algorithms support two output options.

| Option | Returned data | Work saved |
|---|---|---|
| `keep.raw = TRUE` (default) | All seven result fields, including raw labelings, their intervals and raw query IDs | Counts final groups before assigning individual singletons and skips that assignment for excluded labelings |
| `keep.raw = FALSE` | Final partitions, exact intervals, scores, recommendation, queries and cell labels. The raw table is omitted and `queries$raw_partition` is `NA` | Also skips intervals proved to exceed the cap for every start and avoids tracking score crossings between starts when all fail |

A start that exceeds the cap can still beat one that qualifies. MML chooses the winning start under the original scoring and tie rules before applying the cap. The [proof](PROOF.md) explains the lower bound, endpoint ownership and integer comparisons. The Simple and Leiden algorithms retain their existing paths. The new output option applies to Seurat Louvain only.

## Results on the 406-cell graph

The tests used Windows x64, R 4.6.0, Seurat 5.5.0 and one worker. Each row below used 10 random starts, up to 10 iterations, seed 0 and one run per setting. Times include the public enumeration call and generation of membership keys. Peak committed memory includes the R process and its dependencies.

| Range and cap | Output | 9078 time | 9079 time | Partitions / intervals | Peak committed MiB, 9078 → 9079 |
|---|---|---:|---:|---:|---:|
| [0, 1], unlimited clusters | Full | 36.95 s | 7.20 s | 11 / 12 | 472.82 → 472.37 |
| [0, 5], unlimited clusters | Full | 611.03 s | 97.95 s | 1,023 / 1,263 | 492.16 → 491.59 |
| [0, ∞), up to 101 clusters | Full | 30 min timeout | 219.14 s | 2,360 / 2,714 | — → 513.49 |
| [0, ∞), up to 101 clusters | Final only | — | 216.55 s | 2,360 / 2,714 | — → 508.67 |

On both finite ranges, all seven result fields matched 9078 exactly. The time ratios were 5.13× and 6.24× with the cap disabled. For graphs whose scaled total weighted degree fits in 63 bits, 9079 stores weights in 64-bit integers and uses integer score bounds on builds that support 128-bit arithmetic. Ambiguous comparisons use exact arbitrary-precision arithmetic. Both versions visited the same numbers of exact points and right limits on these ranges.

With 10 starts across the full range, [9078 timed out](validation/timeout.json). The [33 fixed resolutions](validation/fixed-comparison.json) checked separately against the 9078 optimizer matched all 406 raw labels at each point. These checks leave the full 10-start comparison open.

The two 9079 modes agreed on every shared final result. Of 3,060 raw labelings, 1,433 exceeded 101 clusters before singleton handling and 1,432 of these qualified afterward. Only the all-singleton labeling was excluded. The first interval that the graph bound could skip began near 531.54. Omitting raw output reduced the R result object from 11.61 to 5.49 MiB. The two single runs give little evidence of a timing benefit from this option. [Ten-start records](validation/ten-starts.json) · [Counts at selected resolutions](validation/probe.tsv)

A separate [one-start test](validation/one-start.json) completed the full range with a cap of 101. All seven fields matched, covering 906 partitions in 961 intervals. The public call took 149.08 s for 9078 and 16.80 and 16.28 s for 9079. The ratio to the new mean of 16.54 s was 9.01×. This test used one start and measured peak working set separately. Its times and memory have a different basis from the table above.

## When the cap saves work

On a [constructed graph](validation/matching.R) with 203 disconnected pairs, only resolutions in `[406, 41412)` qualified. Stopping at the first result above 101 clusters would lose all 101 qualifying intervals. The bound let final-only execution skip both outer ranges, reducing right-limit evaluations from 204 to 101 with identical final results. [Counts](validation/matching.json)

All 12 package test scripts [passed](validation/00check.log). [128 small-graph configurations](validation/edge-comparison.json) covered both Louvain algorithms, both objectives, singleton options, one and two workers, and wide integers. An [independent check](validation/audit.py) tested the bound on all 729 four-vertex graphs with edge weights 0, 1 and 2 under both objectives, and tested 60,000 integer comparisons. [Results](validation/independent.json)

The [validation folder](validation/) contains aggregate results and scripts. The PBMC3k comparison scripts require the same frozen graph and saved runs, which are kept separately. This candidate targets MML's exact Seurat model. Native Seurat uses double precision and can differ at close decisions. [9078 example](../9078/README.md)

### Repeating the checks

Use a scratch copy of this directory because the scripts write new result files. Install 9078 and 9079 in separate R libraries. Set `MML9078_LIB` and `MML9079_LIB` to those library directories. With the package dependencies, jsonlite and Python 3 available, the following checks run without cell data.

```sh
python validation/audit.py
Rscript --vanilla validation/matching.R
Rscript --vanilla validation/edge_cases.R old
Rscript --vanilla validation/edge_cases.R new
```

For the archived comparison, `MML_FROZEN_GRAPH` specifies the RDS containing the graph in `$g`, `MML_TRIALS` the directory of saved runs, and `MML9078_SRC` the original C++ source directory. The test scripts use Windows paths from these variables. The [build record](validation/build-verification.json) covers source and binary checks and the two-CPU setting required by the existing parallel regression test.

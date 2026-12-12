# MML 0.3.1.9080 resumes Seurat Louvain at the first choice that can change

[简体中文](README.zh-CN.md) · [Windows package for R 4.6 x64](downloads/MML_0.3.1.9080.zip) · [R source package](downloads/MML_0.3.1.9080.tar.gz) · [Polynomial bound](POLYNOMIAL.md) · [Correctness of reuse](PROOF.md) · [Checksums](SHA256.json)

At neighboring resolutions, the first several thousand cells may make the same choices. Version 9080 records where a choice can first change. At a crossing, if the random generator entered that start in the same state, execution resumes there. On a 406-cell PBMC3k graph with ten starts and a limit of 101 clusters, the two-worker search over all nonnegative resolutions took 85.64 seconds, down from 176.68. Both versions returned 2,360 qualifying partitions in 2,714 intervals. All seven output fields agreed exactly.

## Why shuffling still permits exhaustive enumeration

With a fixed Jaccard neighbor count, each group choice compares several straight lines. A choice can change only at a crossing. Within an interval, if the earlier decisions agree, the random generator has the same state at the next shuffle. Even when each start returns a fixed partition, the score lines of two starts can still cross. The last step, assigning single cells to other groups, depends only on the numbered labels and the specified rules.

Fix the graph, visit rules, seed and ties. Vary resolution alone. For a fixed or bounded neighbor count and fixed numbers of starts and iterations, the exact reference algorithm has a conservative arithmetic bound of $O_k(n^{15})$ for objective 1 and $O_k(n^{11})$ for objective 2. If the number of positive edges grows at most linearly in the cell count, $O_k(n^8)$ suffices for either objective. The proof also covers polynomially growing numbers of starts and iteration limits, with their costs included. This mathematical proof is separate from the Lean results for Simple.

## Run the search

This example assumes that the package dependencies are installed, the Windows ZIP is in the working directory, and the Seurat object `obj` holds a Jaccard SNN graph built with 20 neighbors.

```r
install.packages("MML_0.3.1.9080.zip", repos = NULL, type = "win.binary")
library(MML)
out <- EnumerateLouvain(
  obj, graph = "RNA_snn", k = 20L, weights = "jaccard",
  workers = 2L, split_points = "auto", r_max = Inf, max_clusters = 101L,
  louvain_engine = "seurat",
  seurat.control = list(algorithm = 1L, modularity.fxn = 1L,
                        n.start = 10L, n.iter = 10L, random.seed = 0L,
                        group.singletons = TRUE, keep.raw = TRUE,
                        resolution = 0.8, accelerate = TRUE)
)
fit <- MMLResults(out)
fit$intervals
fit$queries
fit$settings$search_plan$reuse
```

`algorithm = 1L` selects Seurat Louvain and `2L` adds multilevel refinement. With `modularity.fxn = 1L`, `r_max = Inf` searches all nonnegative resolutions. Objective 2 uses Seurat's upper limit of 1. `resolution = 0.8` requests an additional lookup. `max_clusters = Inf` retains all cluster counts. `keep.raw = FALSE` selects the 9079 final-only mode. Acceleration is on by default. Set `accelerate = FALSE` to restore the 9079 search and scheduling rules within this package. Simple remains the package default.

## Which Simple strategies carry over

| Strategy | How Seurat Louvain keeps its original choices |
|---|---|
| Branch continuation | Restore the visit position, consecutive stability count, numbered groups and empty-group stack before the first possible change. Replayed levels still generate the same permutations. Ties at the crossing receive a separate check. |
| Local updates after a move | Store a conservative margin for a certified winner. Deduct potential losses on neighboring moves. A positive margin skips the entire selection row. Consecutive certified visits can be counted together. |
| Reuse after contraction | Reuse a reduced graph if the full ordered labeling on the original graph agrees. Skip a newly created singleton level if every edge is certified to give a nonpositive score. |
| Exact arithmetic | Use integer bounds for quick decisions and resolve uncertain cases exactly. Track crossings as fractions. Compact graphs use 64-bit internal edge sums with arbitrary-precision squared sums and final products. |
| Parallel intervals | Automatic mode adds cuts near lower resolutions. Free workers claim the next interval from a queue. `split_points = numeric()` selects one initial interval. |

Seurat keeps its own random visits, singleton handling and comparisons between starts. The strict-gain cluster cutoff, donation of live branches, simultaneous execution of groups of branches and disk checkpointing remain specific to Simple. The engines differ in their tie rules, random draws and stopping rules. Leiden retains its existing path.

## Measurements with identical inputs and outputs

| Graph | Cells | Resolution | Workers | 9079 s | 9080 s | Speedup | Partitions / intervals |
|---|---:|---|---:|---:|---:|---:|---:|
| PBMC3k | 406 | [0, 1] | 1 | 6.645 | 2.410 | 2.76× | 11 / 12 |
| PBMC3k | 406 | [0, 5] | 1 | 95.825 | 68.655 | 1.40× | 1,023 / 1,263 |
| PBMC3k | 406 | [0, 5] | 2 | 71.20 | 38.16 | 1.87× | 1,023 / 1,263 |
| PBMC3k | 406 | [0, ∞) | 1 (CPU 22) | 238.77 | 167.37 | 1.43× | 2,360 / 2,714 |
| PBMC3k | 406 | [0, ∞) | 1 (CPU 12) | 123.48 | 97.17 | 1.27× | 2,360 / 2,714 |
| PBMC3k | 406 | [0, ∞) | 2 | 176.68 | 85.64 | 2.06× | 2,360 / 2,714 |
| Shekhar | 4,641 | [0, 0.02] | 1 | 15.035 | 2.150 | 6.99× | 2 / 2 |
| NormalFibro | 20,000 | [0, 0.0005] | 1 | 32.83 | 3.71 | 8.85× | 1 / 1 |

Each pair used the same graph, logical CPUs, worker count and output options. Tests ran on Windows x64 with R 4.6.0, algorithm 1, objective 1, strict Jaccard weights, 20 neighbors, seed 0, ten starts, up to ten outer iterations per start, singleton assignment and raw output. Bounded runs allowed all cluster counts. Full runs applied the cap of 101 to the final groups. One-worker calls used one interval. Two-worker calls used each version's automatic cuts. Times cover the public enumeration call and result retrieval. The ratio is 9079 time divided by 9080 time. Single-worker bounded times are means of two calls per version. All other entries are one call per version per setting. The two single-worker full comparisons used different logical CPUs. Concurrent local jobs can affect wall times.

The two larger graphs cover short initial ranges with just two and one final partitions, respectively. In the 20,000-cell range, 6,434,623 visits were reused from earlier decisions and 36,855,527 were skipped by the stay test. `arc_reads` counts adjacency entries read to gather candidates. Gains were smaller at higher resolutions on the full 406-cell graph. An earlier candidate was slower in both single-worker full comparisons. Both improved after introducing the integer lower bound on fresh coarse levels. The [earlier results and a trial affected by competing work](validation/development.json) are separate from the [final timings, CPU times and memory measurements](validation/timings.json).

## Check the result

All 13 [package test scripts](validation/00check.log) passed. The [Windows ZIP comparison](validation/zip-validation.json) covered 47 synthetic graphs and 364 configurations. Another two-worker check ran for 356 configurations. Eight tested zero alone. The seven fields cover raw output, final partitions, intervals, scores, recommendations, queries and per-cell query labels. The first two suites included 3,372 exact endpoint ownership checks and 182 interior point intervals, counted by configuration. [Independent integer checks](validation/certificates.json) evaluated 100,000 coarse comparisons and 85,356 neighboring moves.

On the 406-cell graph, [all 50 points](validation/native.tsv) from 0.1 to 5 in steps of 0.1 agreed with Seurat 5.5.0 after canonicalizing labels. Native Seurat uses double precision and can disagree near ties, as in the [9078 organoid example](../9078/README.md).

Use a scratch copy of this directory and install 9079 and 9080 in separate R libraries. The POSIX shell commands below use `LIB9079` and `LIB9080` for the two library paths. The scripts generate the synthetic graphs. The [timing script](validation/measure.R) reads the separately stored frozen inputs from environment variables. See the [build record](validation/build-verification.json) for archive and library checks.

```sh
python validation/certificates.py
MML_TEST_LIB="$LIB9079" Rscript --vanilla validation/seurat-parity.R baseline
MML_TEST_LIB="$LIB9080" Rscript --vanilla validation/seurat-parity.R candidate
MML_TEST_SUITE=cache MML_TEST_LIB="$LIB9079" Rscript --vanilla validation/seurat-parity.R baseline
MML_TEST_SUITE=cache MML_TEST_LIB="$LIB9080" Rscript --vanilla validation/seurat-parity.R candidate
MML_TEST_LIB="$LIB9079" Rscript --vanilla validation/seurat-hierarchy.R baseline
MML_TEST_LIB="$LIB9080" Rscript --vanilla validation/seurat-hierarchy.R candidate
```

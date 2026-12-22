# R and Python enumeration on the Digits and HAR graphs

## Objective and conclusion

The released MML R package reproduced every distinct partition and its exact resolution set on both primary graphs. This holds for the full nonnegative half-line and for separate enumerations of the closed window [0, 6]. The full paths contain 11,708 distinct memberships across the two datasets. The two windows contain 496 memberships already represented in the full paths. All matched exact classical modularities also agree.

This experiment tests the output of two language interfaces and their compiled implementations on fixed inputs. The evidence supports equality for these graphs, vertex orders, engine settings and domains. It cannot establish correctness for arbitrary input graphs or other engines.

## Versions and provenance

| Code | Implementation | Source and evidence |
|---|---|---|
| A | Historical Python Compact, `MML-9044-Simple-FFI-1` | [V2 archive at fd5785f](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/tree/fd5785f388fa3a618cfd72321fe0d2d4fdeb34e2/experiments/cross_domain/v2). Full matrices and candidate tables retained outside Git were authenticated against that commit. |
| B | Python distribution `mml-clustering 0.3.1b13`, native worker `SUNLouvainPath-0.1` | [Python source at 2483410](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/tree/2483410daa53d1ca23625c5baee610152559d36a/python). The primary reference is [the completed V3 run at 0df2da0](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/tree/0df2da0f0fdad60b06be0ff14ae8c2a84562108d/experiments/cross_domain/v3). |
| C | R package `MML 0.3.1.9080`, `MML.dll`, algorithm identifier `SUNLouvainPath-0.1` | [Git release v0.3.1.9080](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/tag/v0.3.1.9080), commit `ff59487250557d6c07418efc9e108741ceea7bc8`. Installed Windows binary built under R 4.6.0, run under R 4.6.2. |

The release ZIP SHA-256 matched the publisher's [SHA256SUMS](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/download/v0.3.1.9080/SHA256SUMS). All 31 installed files matched the archive byte for byte. Each R process obtained the active library path from the loaded DLL table and checked the binary digest. The [manifest](results/run_manifest.json) records the executable, installation, DLL, dependency versions, Git state, file hashes, parameter settings and timestamps.

| Artifact | SHA-256 |
|---|---|
| R release ZIP | `cf1cf579a6dd0a93386726f3a2842a20a0da1796f1ebdb96779addc429aff3ef` |
| Loaded R DLL | `4e81ffc795952d39917ec2a1eab161c3a5318abd75f3f40b02bfce80033bd49d` |
| V3 Python worker | `80811eca177da4be4ed8da77bb0ae13d482f30dbae553e3c048324dd73a6aebf` |

The [R C++ sources](../../../../MML/src/) and [Python native sources](../../../../python/native/) implement the same deterministic Simple Louvain rules and share code ancestry. R uses a separately built DLL and Python uses an executable. Their native sources differ, including optimizations for reusing work across branches and contractions. The shared algorithm identifier does not guarantee binary or source identity. Separately executed paths can still share an algorithmic defect.

## Input equivalence

We regenerated V3 inputs using the pinned transformation code. Digits retains scikit-learn row order with pixels divided by 16. HAR uses the official test features at their original scale in file order, covering nine subjects. We excluded each observation from its own 20 nearest neighbors, used squared Euclidean distances for ranking and broke ties by original index. At the twentieth neighbor there were 95 tied rows in Digits and none in HAR. All positive off-diagonal overlaps were retained.

| Graph | Observations | Features | Undirected edges | Connected components | Graph check |
|---|---:|---:|---:|---:|---|
| Digits | 1,797 | 64 | 106,936 | 1 | PASS |
| HAR | 2,947 | 561 | 267,479 | 1 | PASS |

The primary run required exact equality to the authenticated cached neighbor matrix and weighted CSR arrays. The graph transfer used sorted little-endian int32 triples of zero-based row indices and shared-neighbor counts. R shifted matrix indices by one, retained original row IDs as character strings, and reconstructed both directions of each edge with weight *t* / (40 − *t*). We injected the graph into a minimal Seurat object with a placeholder assay. No normalization, dimensionality reduction or neighbor search ran in R.

Before either study graph was enumerated, Python checked the actual Seurat graph's returned CSC row indices, column pointers, binary64 weights and ordered IDs. Every edge, overlap, weight, component count, symmetry, zero diagonal and weighted CSR digest matched. The R caller checked the saved object and slots again for each domain. See [input fingerprints](results/input_comparison.csv).

## R enumeration and separation of evidence

A synthetic graph with 35 triangles returned 35 clusters below 105/2 and 105 clusters from 105/2 onward. The smoke test checked exact endpoint parsing, right-hand ownership and recovery beyond the default 101-cluster limit.

Each study call used the public interface in [enumerate.R](scripts/enumerate.R). The graph contained all cells in their original order. The Simple engine used its deterministic visit and tie rules with no external singleton merging or random perturbation.

```r
fit <- MML::EnumerateLouvain(obj, graph = "RNA_snn", k = 20L,
    weights = "jaccard", split_points = "auto", r_max = limit,
    max_clusters = Inf, workers = 4L, louvain_engine = "simple")
result <- MML::MMLResults(fit)
```

We set `limit` to numeric `Inf` or `6` in separate processes. The only study data supplied to R were the graph and vertex identities. R consumed no labels, previous partitions, scores or resolution records. The second-stage validator required completion and file hashes for all four R calls before opening any historical path evidence. The primary analysis used verified A and B records. A separate replay regenerated B from the raw-data graphs after repeating all four R calls.

The machine ran Windows 11 x64 on an AMD Ryzen 9 9900X3D. Calls ran sequentially with four workers and single-threaded numerical libraries. The [R session](results/r_session_info.txt) used Matrix 1.7-8 and SeuratObject 5.4.0. Seurat 6.0.1 was installed. The Seurat Louvain engine was inactive.

## Comparison rules

1. Check the cell order, matrix row map and cluster counts. Relabel each vector in first-appearance order. Require unique canonical vectors and a bijection. Use SHA-256 to locate candidates and compare every canonical entry elementwise.
2. Read character fields `result$intervals$lower` and `upper` as exact rational numbers with a separate infinity marker. Keep the two logical inclusion flags. Neither printed decimal endpoints nor a tolerance enter the comparison.
3. Sort segments, retain isolated closed points and join touching runs of the same membership only when the union is connected. Require unique ownership at each finite boundary, coverage from closed zero to the domain end, and at least one nonempty support for each partition. Compare all runs per matched membership. Intersect full paths with [0, 6] using rational arithmetic, including a possible singleton at 6.
4. Compare `result$scores$modularity_exact` as fractions separately from membership and support. The checks do not use ARI, cluster count alone or a digest alone as evidence of membership equality.

## Results

Times measure the public R function with `system.time` in the primary run. [Process timings](results/runtime_summary.csv) also include package loading, input checks and export. The four enumeration calls took 52.58 seconds altogether.

| Graph | Domain | Partitions | Raw / normalized intervals | Partitions with disjoint runs | Isolated points | Unbounded runs | R seconds |
|---|---|---:|---:|---:|---:|---:|---:|
| Digits | [0, ∞) | 4,096 | 4,129 / 4,129 | 31 | 0 | 1 | 9.70 |
| Digits | [0, 6] | 102 | 110 / 110 | 6 | 0 | 0 | 0.40 |
| HAR | [0, ∞) | 7,612 | 7,703 / 7,703 | 88 | 1 | 1 | 40.25 |
| HAR | [0, 6] | 394 | 427 / 427 | 31 | 0 | 0 | 2.23 |

Every [R path](results/path_integrity.csv) has complete coverage, zero gaps, zero conflicting owners and no duplicate canonical partitions. The full paths reach 1,797 and 2,947 clusters respectively. HAR has one [isolated point](results/isolated_points.csv) with 57 clusters at the exact resolution `18423862126907399723883102232/2351477507898687865539265475`. The point belongs to the same membership in all three implementations.

| Comparison | Digits matches | HAR matches | Memberships | Resolution sets | Exact Q₁ |
|---|---:|---:|---|---|---|
| B full vs C full | 4,096 | 7,612 | PASS | PASS | PASS |
| B independent window vs C independent window | 102 | 394 | PASS | PASS | PASS |
| Clipped B full vs C independent window | 102 | 394 | PASS | PASS | PASS |
| Clipped C full vs C independent window | 102 | 394 | PASS | PASS | PASS |
| A full vs C full | 4,096 | 7,612 | PASS | PASS | PASS |
| Clipped A full vs C independent window | 102 | 394 | PASS | PASS | PASS |
| Historical standalone A window vs C window | — | — | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED |

There were zero missing, extra or conflicting memberships, unequal supports, mismatched endpoints, differing inclusion flags, isolated-point mismatches or Q₁ discrepancies in all available pairs. The [partition table](results/partition_comparison.csv) and [interval table](results/interval_comparison.csv) identify the corresponding [per-partition records](results/details/). Raw record order and segmentation agreed. For each row of each primary path, the [R cluster labels](results/label_representation.csv) equaled the stored zero-based B labels plus one. This representational difference does not change any grouping.

## Reproduction and limitations

The [primary ledger](results/validation_summary.csv) contains 44 PASS, 0 FAIL and 2 NOT VERIFIED. A retained the complete full-domain matrices and exact supports. Each original standalone A window lacks its own archived matrix and intervals. Clipping A is direct evidence about its full path restricted to the window. It cannot verify the missing historical standalone files.

The [cache-free replay](results/replay/byte_comparison.csv) used the same installed software, the original HAR download and bundled Digits. It reproduced all four R matrices, interval tables and candidate tables byte for byte. The four freshly enumerated B matrices and interval tables matched the pinned V3 hashes. Its [separate ledger](results/replay/validation_summary.csv) marks all A-dependent comparisons unavailable by design. This replay tests reproducibility on one machine. Sampling, selection, annotation-based analyses, plots and other datasets were outside scope.

Follow the [reproduction instructions](README.md) for dependencies, input reconstruction, archive authentication and optional replay packaging. From this directory, run the following after preparing the documented environment.

```powershell
.\run.ps1 @params -Work $run
& $py -B scripts/verify_results.py (Join-Path $run 'comparison/results')
```

The two primary graphs therefore have direct cross-language evidence for identical partitions and resolution intervals, including every isolated point and disjoint component.

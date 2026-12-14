# Computational reproducibility and validation

[Study results](README.md) · [Supplementary methods](SUPPLEMENTARY_TEXT.md) · [Design](configs/design.json) · [Validation by path](results/validation_summary.csv)

## Implementation and environment

The analysis used the [compact Simple Louvain binding](../../../pending/python-compact/) with native version `MML-9044-Simple-FFI-1`. The [build record](../results/environment.json) and [run manifest](results/run_manifest.json) identify the source files, compiled library, dependencies and computation settings. The reference calculation used commit `031a676`. Commit `9654a79` corrected the plotting module import and regenerated the exports from the frozen selections.

| Component | Reference configuration |
| --- | --- |
| Platform | Windows 11, AMD Ryzen 9 9900X3D, 12 cores, 24 logical processors, 93.6 GiB RAM |
| Native build | WinLibs GCC 14.2.0 POSIX, Boost 1.86.0 |
| Python environment | Python 3.12.7, NumPy 1.26.4, SciPy 1.14.0, pandas 2.2.2, scikit-learn 1.7.2, Matplotlib 3.10.7 |
| Native workers | Four for enumeration, one for each point query |
| Thread limits | One thread each for BLAS, OpenMP and NumExpr |
| Source tree | `3b1e41412734b39c1050e34425d6d50e008b8467` |
| Native library SHA-256 | `76136cd71aebf0a996838415bb6f2d26c4f42f54a02c1c9e37382cd77b979240` |

## Validation results

**Input and path consistency.** The [regression suite](results/logs/regression.txt) included the isolated ten-cell endpoint at 45/17, the HESC reference, strict weights, neighbor ties, cluster renumbering and silhouette calculations. All seven tests passed. For the three original cohorts at 20 neighbors, the regenerated graph and membership hashes, exact modularity scores and interval records matched the initial analysis. Reuse of full-sample silhouette scores was conditional on these checks. On the 10- and 30-neighbor graphs, all eligible candidates were scored using a common distance matrix for each cohort and graph.

**Interval geometry.** Validation covered endpoint inclusion, unique ownership of shared boundaries, connected runs, disjoint occurrences of the same partition, singleton intervals and infinite tails. The two independent enumerations of [0, 6] matched the restricted full paths. Across 11 paths, all 226 rational probes agreed with single-point evaluations in canonical membership and exact modularity. These probes included all six singleton intervals, additional endpoints, interior points and the final unbounded intervals. The sampling seed was 87123 plus the neighborhood size and vertex-order seed. [Path records](results/paths/)

**Query validation.** Each primary cohort contributed 1,332 independent point calls across the fixed resolution, three uniform grids and two adaptive budgets. The memberships and exact modularity values of all 2,664 calls agreed with the enumerated paths. The adaptive query sequences were reconstructed from the observed responses. For each cohort the 61-query trace matched the first 61 entries of the independent 601-query trace. The alternate-window sensitivity analysis used interval replay. [Query records](results/queries/)

**Numerical precision.** The [pilot](results/logs/pilot.csv) compared partitions with approximately 2, 10, 50 and 100 clusters per cohort. The Davies–Bouldin implementation calculated within-cluster scatter from direct residual norms. Floating-point residuals for singleton clusters accounted for the largest differences from scikit-learn. Across 12 comparisons, the maximum absolute discrepancy was 1.78 × 10⁻¹⁵ against a direct group-wise calculation and 9.78 × 10⁻⁹ against scikit-learn. All primary candidates had valid scores. Comparisons used unrounded values.

**Selection and external evaluation.** The [selection hashes](results/blind/frozen.json) were verified before evaluation against the annotations. The primary criterion-specific and common sets of eligible partitions coincided. The independent checks compared the memberships and scores of selected partitions, recomputed the retrospective maxima, and verified all 140 ARI gap identities with rational arithmetic. ARI for the selected partitions and maxima agreed with scikit-learn to within 10⁻¹⁴. [Independent checks](results/logs/delivery_checks.csv) · [Gap components](results/ari_gap_decomposition.csv)

## Resource measurements

The table reports wall time in seconds for the original vertex order at 20 neighbors. Point queries include graph preparation, native execution, output construction and membership normalization for each call. Path enumeration includes one graph preparation, the search, classical modularity and output construction. Feature preprocessing and additional geometric scores were timed separately. The worker counts and frequency of graph preparation differed between the two procedures.

| Computation | Digits | HAR |
| --- | ---: | ---: |
| Uniform grid, 61 queries | 1.500 | 3.369 |
| Adaptive search, 61 queries | 1.317 | 3.146 |
| Uniform grid, 601 queries | 12.771 | 31.539 |
| Adaptive search, 601 queries | 12.663 | 31.476 |
| Enumeration in [0, 6] | 0.277 | 1.416 |
| Full nonnegative path | 6.180 | 22.604 |

Active computation totaled 382.99 seconds, including regression tests, sensitivity analyses, evaluation and plotting. Following the plotting import correction, export resumed from the frozen selections. A subsequent checkpoint replay took 33.49 seconds. The selections, ARI maxima, gap decomposition, coverage tables, supplementary tables and combined PDF matched the reference outputs by SHA-256.

Process memory was sampled every 50 ms during search and enumeration. Task-level monitoring sampled each worker process tree every 200 ms. Peak sampled task memory was 533.2 MiB for HAR at 30 neighbors. The estimate excludes the orchestration process and any transients between samples. The timings represent a single execution on the reference system.

[Stage timings](results/runtime_summary.csv) · [Task memory](results/logs/har_k30.json) · [Recovery record](results/logs/recovery.json) · [Checkpoint replay](results/logs/resume_check.json)

## Replication

The following commands use PowerShell 7 and Python 3.12 from `experiments/cross_domain/v2`. The setup target downloads and verifies the toolchain and dataset archives, installs the [locked dependencies](../requirements.lock.txt) and compiles the binding. The test target checks the source and native digests against the reference build. These digests depend on file bytes, including line endings.

```powershell
$cache = Join-Path $env:LOCALAPPDATA 'MML-cross-domain'
$results = Join-Path $cache 'v2-reproduction/all'
.\run.ps1 setup -Cache $cache
.\run.ps1 test -Cache $cache
.\run.ps1 all -Cache $cache -Results $results
```

The `all` target performs the searches, enumerations, blinded selections, evaluation and plotting. The [job definitions](scripts/jobs.py) specify the two sampling tasks and 11 path computations. The `p0` target includes the sampling comparison and the six graphs in the neighborhood analysis. The `digits` and `har` targets restrict execution to the respective datasets. The `job` target accepts individual task names, such as `-Job har_k30`.

Completed searches and graph computations can be reused after verification of their stored hashes. Interrupted native calls restart at the beginning of the call. Independent configurations require distinct results directories. The `blind` and `evaluate` targets operate on complete runs. The `plots` target regenerates figures from the specified results directory. In the absence of `-Results`, plotting uses the archived tables in `results/`.

The independent verification script requires a complete regenerated run, including membership matrices, candidate scores and intermediate tables. The repository contains summary tables, exact intervals, vertex maps, query records, selection hashes and figure data. The larger membership matrices and intermediate tables are generated locally.

```powershell
$env:MML_CACHE = $cache
$env:MML_SOURCE = (Resolve-Path '../../..').Path
$env:MML_V2_RESULTS = $results
& (Join-Path $cache 'venv/Scripts/python.exe') tests/verify_delivery.py
```

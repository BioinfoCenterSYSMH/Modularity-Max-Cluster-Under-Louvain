# Resolution sampling in handwritten digits and human activity data

[Extended analysis](v2/README.md) · [Prespecified protocol](protocol.md) · [Data and code for the initial analysis](results/) · [Computational validation](v2/VALIDATION.md)

## Study design

The initial analysis quantified the fraction of distinct Simple Louvain partitions recovered by uniform resolution grids. The [extended analysis](v2/README.md) evaluated adaptive sampling, two additional selection criteria, and sensitivity to graph construction and vertex order.

The datasets comprised 1,797 [handwritten digits](https://scikit-learn.org/stable/modules/generated/sklearn.datasets.load_digits.html) and 2,947 sensor windows from the nine test participants in [UCI Human Activity Recognition Using Smartphones (HAR)](https://archive.ics.uci.edu/dataset/240/human+activity+recognition+using+smartphones). Each cohort was clustered jointly. A sensitivity analysis retained alternate HAR windows within each participant in file order, yielding 1,475 observations. This subset shares observations with the full cohort. Recording boundaries cannot be inferred from the released feature tables.

For each cohort, the analysis used an unpruned Jaccard shared nearest neighbor graph with 20 neighbors, fixed vertex order and deterministic Simple Louvain rules. Enumeration covered all nonnegative resolutions with no cluster cap. Coverage within [0, 6] was calculated from distinct membership vectors, counting a partition once even when it recurred in disjoint intervals.

## Resolution coverage

| Cohort | Undirected edges | Full path, intervals | Full path, partitions | Partitions in [0, 6] | Step 1 | Step 0.1 | Step 0.01 | Missed at step 0.01 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Digits | 106,936 | 4,129 | 4,096 | 102 | 7 | 50 | 96 | 6 |
| HAR | 267,479 | 7,703 | 7,612 | 394 | 7 | 61 | 283 | 111 |
| HAR, alternate windows | 131,665 | 3,509 | 3,464 | 214 | 7 | 56 | 176 | 38 |

The three grids included both endpoints and comprised 7, 61 and 601 queries. At step 0.01, coverage was 94.12% for Digits, 71.83% for HAR and 82.24% for the alternate-window subset. Extending the range beyond 6 added 3,994, 7,218 and 3,250 distinct partitions, respectively. On the HAR graph, a 57-cluster partition occurred at a single resolution near 7.84. The [interval table](results/har/intervals.csv) records its exact bounds and endpoint inclusion.

[Coverage figure](results/figures/01_coverage.svg) · [Source data](results/figures/01_coverage.csv)

## Selection and agreement with reference labels

For each search, partitions were selected by maximizing either mean Euclidean silhouette width or classical modularity. Silhouette was evaluated on all observations for every partition with 2 to *n* − 1 clusters. The two selections were recorded before comparison with digit or activity labels by the adjusted Rand index (ARI). The maximum ARI was computed retrospectively over all partitions in each search.

| Cohort | Clusters at maximum silhouette | Silhouette selection ARI | Clusters at maximum Q | Classical Q | Modularity selection ARI | Maximum ARI on the full path |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Digits | 9 | 0.73841 | 12 | 0.84708 | 0.86775 | 0.87476 |
| HAR | 2 | 0.33061 | 14 | 0.75711 | 0.56760 | 0.58533 |
| HAR, alternate windows | 2 | 0.32856 | 8 | 0.69004 | 0.53119 | 0.58948 |

The 601-point grid recovered both full-path optima and the maximum-ARI partition in each cohort. Coarser sampling affected the selected partition. In Digits, the seven-point grid yielded a silhouette of 0.18157 and an ARI of 0.84824. The full-path silhouette optimum reached 0.18293 with an ARI of 0.73841. One cluster contained 169 images of the digit 3 and 146 of the digit 9.

The HAR silhouette optimum grouped all 1,387 walking windows together. The other cluster contained 1,554 of the 1,560 sitting, standing and lying windows. Both clusters included all nine participants. Agreement with participant identity was low (ARI 0.00026). The two clusters primarily distinguished locomotion from stationary postures across the observed participants.

[Selection by search method](results/figures/02_blind_selection.svg) · [Cluster composition](results/figures/03_composition.svg) · [Digit examples](results/figures/04_digits_examples.svg) · [Digit counts](results/digits/composition_digit_P14.csv)

## Computation and reproducibility

The [compact Python binding](../../pending/python-compact/) used four native workers for enumeration and one for each independent point query. The following wall times are single observations on Windows 11 with an AMD Ryzen 9 9900X3D. The grid timings include repeated graph preparation. Silhouette scoring is reported separately.

| Measurement | Digits | HAR | HAR, alternate windows |
| --- | ---: | ---: | ---: |
| Complete path (s) | 9.531 | 35.263 | 7.770 |
| Enumeration in [0, 6] (s) | 0.385 | 2.102 | 0.579 |
| 601 independent queries (s) | 12.117 | 27.898 | 13.569 |
| Full-path silhouette scoring (s) | 16.254 | 78.342 | 7.961 |
| Peak sampled process-tree memory (MiB) | 316.6 | 515.1 | 292.0 |

The 2,010 independent point queries agreed with the corresponding path intervals in membership and exact modularity. Independent enumeration of [0, 6] also agreed with the restricted full paths at the tested boundaries and interior points.

[Environment](results/environment.json) · [Regression tests](results/validation.txt) · [Digits audit](results/digits/audit.json) · [HAR audit](results/har/audit.json) · [Alternate-window audit](results/har_stride2/audit.json)

### Replication commands

The commands below use PowerShell 7 and Python 3.12 from `experiments/cross_domain`. The setup stage verifies the downloaded archives, installs the [locked dependencies](requirements.lock.txt) and builds the native library. The separate results directory preserves the reference tables.

```powershell
$cache = Join-Path $env:LOCALAPPDATA 'MML-cross-domain'
$results = Join-Path $cache 'v1-reproduction'
.\run.ps1 setup -Cache $cache -Results $results
.\run.ps1 test  -Cache $cache -Results $results
.\run.ps1 all   -Cache $cache -Results $results
.\run.ps1 plots -Cache $cache -Results $results
```

The [Digits](results/digits/), [HAR](results/har/) and [alternate-window](results/har_stride2/) directories contain graph summaries, exact intervals, candidate scores, query records, selections, label comparisons and resource measurements. Membership matrices are regenerated under `<Cache>/intermediates/<cohort>/members.npy`. The field `matrix_row` in `candidates.csv` indexes partitions, and `rows.csv` records sample order. Each `members.json` contains the matrix shape and SHA-256 digest.

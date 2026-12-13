# Exhaustive Louvain enumeration beyond single-cell transcriptomics

This supplement asks how much of a deterministic Louvain path finite queries cover, how the choice of criterion affects agreement with reference annotations, and how graph construction changes what that path can attain. The analysis uses the compact Simple Louvain binding in [pending/python-compact](../../../pending/python-compact). The two cohorts serve as cross-domain examples for a single-cell methods study.

[Manuscript draft](SUPPLEMENTARY_TEXT.md) · [Chinese results report](REPORT_CN.md) · [Reproducibility and checks](VALIDATION.md) · [Figure PDF](results/figures/Supplementary_Figure_Sx.pdf)

![Cross-domain coverage, criterion agreement, activity composition and sensitivity to neighborhood size](results/figures/Supplementary_Figure_Sx.png)

## Main observations

| Cohort | Non-negative path | Within [0, 6] | Grid, 61 | Adaptive, 61 | Grid, 601 | Adaptive, 601 |
|---|---:|---:|---:|---:|---:|---:|
| Digits | 4,096 | 102 | 50 | 48 | 96 | 101 |
| HAR | 7,612 | 394 | 61 | 59 | 283 | 301 |

All entries count distinct assignments. The density comparison uses the same closed window throughout. Increasing the upper bound added 3,994 and 7,218 partitions beyond those found in the window. Both 601-query baselines recovered the within-window modularity, silhouette, Davies–Bouldin and post hoc ARI optima. The width rule needs the exact path.

| Cohort at k = 20 | Classical modularity | Mean silhouette | Davies–Bouldin | Longest interval | Post hoc maximum |
|---|---:|---:|---:|---:|---:|
| Digits | 0.8678 | 0.7384 | 0.2334 | 0.8194 | 0.8748 |
| HAR | 0.5676 | 0.3306 | 0.3306 | 0.4951 | 0.5853 |

These are ARIs for full-path candidates with 2–101 clusters. Extending the Digits search from [0, 6] to the half-line reduced the best Davies–Bouldin index and the corresponding ARI. Across k = 10, 20, 30, the highest attainable ARIs were 0.8861, 0.8748, 0.8576 for Digits and 0.5847, 0.5853, 0.6180 for HAR.

## Data and design

- **Digits.** All 1,797 samples from scikit-learn, divided by 16 in the original 64-dimensional space. [Dataset description](https://scikit-learn.org/stable/modules/generated/sklearn.datasets.load_digits.html)
- **HAR.** The 561 published features at their released scale. We jointly clustered 2,947 windows from the nine official test participants. We checked that the 21 training participants were disjoint. The alternate-window sensitivity set retained the first, third and subsequent odd-numbered rows within each participant, preserving global file order. The resulting 1,475 windows overlap the main cohort. Recording boundaries cannot be recovered from these feature tables. [Official UCI dataset](https://archive.ics.uci.edu/dataset/240/human+activity+recognition+using+smartphones)
- **Graphs.** We reused [the original transforms](../common.py). Each row has k distinct non-self neighbors ordered by squared Euclidean distance and then numeric row ID over all candidates. Sparse incidence multiplication gives overlap t. All off-diagonal pairs with t > 0 have Jaccard weight t/(2k − t). Enumeration uses strict Jaccard encoding and all cluster counts.
- **Search.** We used r = 1, grids of step 1, 0.1 and 0.01, and two independent adaptive budgets. Our heuristic starts at 0, 1, …, 6 and prioritizes the widest interval with unequal endpoint memberships, then the smallest left endpoint. It bisects using rational midpoints, discarding widths ≤ 10⁻⁸. Initial calls count toward each budget. Equal endpoint partitions can hide interior changes. This heuristic has no completeness guarantee. Each baseline used independent single-point calls before post hoc path validation.
- **Selection.** The primary domain has 2–101 clusters. We maximize exact classical Newman–Girvan modularity at a fixed reference definition, maximize full-sample Euclidean silhouette, minimize mean worst-case centroid scatter ratio (Davies–Bouldin), or maximize the widest connected resolution interval per partition. Width is measured after intersection with the requested domain. It is never summed over separated runs. The singleton tail retains infinite width and fails primary eligibility. Digest order breaks display ties. Unrestricted V1 modularity and silhouette are reported separately at k = 20.
- **Evaluation.** We hash blind selections before evaluating labels. For any eligible sampled set S contained in the matching exact set E, write M(S) for the highest ARI against the annotations. Search gap = M(E) − M(S), selection gap = M(S) − ARI(selected), total gap = their sum. The post hoc maximum is conditional on graph, traversal and eligibility. ARI quantifies within-cohort agreement at the annotation granularity. The analysis makes no out-of-sample predictions.

## Reproduce on Windows

Run in PowerShell 7 from this directory. The setup target reuses the V1 source build and its locked Python 3.12 environment, including WinLibs POSIX GCC and Boost. With the existing verified cache, start at test. Set **-Cache** consistently to choose a different local cache. Setup needs network access for missing archives and wheels.

```powershell
.\run.ps1 setup
.\run.ps1 test
.\run.ps1 all
.\run.ps1 plots -Results 'F:\MMLProj\.mml-cross-domain\v2-reproduction\all'
```

By default, fresh runs write to `<Cache>/v2-reproduction/<target>`. The plots target alone redraws the checked-in data. Use `-Results <directory>` to direct all stages to one specified output. Repeating the command resumes verified query-method and graph checkpoints. Interrupted individual native calls restart from the beginning. Failure details are written to `logs/errors.log`. Use separate output folders for separate configurations.

```powershell
.\run.ps1 p0
.\run.ps1 digits
.\run.ps1 har
.\run.ps1 job -Job search_har
.\run.ps1 job -Job digits_k30
.\run.ps1 blind
.\run.ps1 evaluate
```

The last two stages consume a completed all-cohort run. The digits and har targets run their own cohorts and emit tabular results. The all target adds both seeded vertex orders and the alternate-window sensitivity analysis to P0. Single-job names and checkpoint behavior are defined in [jobs.py](scripts/jobs.py). Inspect the [configuration](configs/design.json) and [test and provenance notes](VALIDATION.md).

## Data guide

- [Coverage](results/coverage_summary.csv) and [adaptive queries](results/adaptive_search_summary.csv) report actual costs, stop reasons and recovery of any/all tied optima. The fixed r = 1 result is evaluated against the same window as the grids.
- [Selections](results/criterion_selection.csv), [common valid set](results/common_valid_selection.csv), [post hoc maxima](results/oracle_ari.csv) and [gap components](results/ari_gap_decomposition.csv) are keyed by cohort, k, seed, method and eligibility. Interval metadata attached to sampled selections comes from subsequent verification.
- [Graph sensitivity](results/graph_sensitivity.csv), [node order](results/node_order_sensitivity.csv) and [stride-2](results/har_stride2_sensitivity.csv) separate the three perturbations. Seed 0 denotes the original order. Cluster IDs and P identifiers are local to one path. Membership SHA-256 is computed after restoring original sample order and renumbering by first appearance.
- [Table Sx-a](results/tables/Table_Sx_a.csv) and [Table Sx-b](results/tables/Table_Sx_b.csv) accompany the [four source tables](results/figure_source_data/) and [figures](results/figures/). [Timings](results/runtime_summary.csv) use one native worker per sampled query and four for exhaustive paths. Different worker counts and repeated graph preparation limit algorithm-level timing comparisons.
- [Validation](results/validation_summary.csv) covers exact endpoints, interior probes, cache consistency and ARI identities. Detailed search traces record the actual query sequence. Full membership arrays, feature data and transient pool tables are local reproduction products.

All reported effects are descriptive for these graphs and fixed rules. Two additional traversals probe order dependence. The alternate-window analysis cannot establish temporal independence. No label-based choice of k or selection rule was made for deployment.

For a second check of the regenerated tables and winners, run the following commands after a complete all-cohort run. The verification script uses the local membership matrices and checks the files produced in the specified results directory.

```powershell
$env:MML_CACHE='F:\MMLProj\.mml-cross-domain'
$env:MML_SOURCE=(Resolve-Path '../../..').Path
$env:MML_V2_RESULTS=Join-Path $env:MML_CACHE 'v2-reproduction/all'
& "$env:MML_CACHE/venv/Scripts/python.exe" tests/verify_delivery.py
```

# Cross-domain regression validation

## Objective and scope

This study asks whether changing the Python implementation of MML changes the cross-domain results used for Supplementary Fig. 7. The reference is the archived [V2 experiment](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/tree/fd5785f388fa3a618cfd72321fe0d2d4fdeb34e2/experiments/cross_domain/v2). We retained its data, graph rules, search policies, eligibility domains, assessment criteria and perturbations. All claims below concern these graphs and traversal orders. The exercise does not establish equivalence on arbitrary inputs or performance on unseen subjects.

## Versions and provenance

| Component | Evidence |
|---|---|
| V2 reference archive | `fd5785f388fa3a618cfd72321fe0d2d4fdeb34e2` |
| V2 computation | Run HEAD `031a676cd3f5c76d7c438cddcb25c2b112ce6202`, compact source tree `3b1e41412734b39c1050e34425d6d50e008b8467` |
| V2 binding | Standalone `mml_native` and in-process `mml9044.dll`, reporting `MML-9044-Simple-FFI-1` |
| Fetched main and V3 MML source | [2483410daa53d1ca23625c5baee610152559d36a](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/commit/2483410daa53d1ca23625c5baee610152559d36a) |
| Git release | [v0.3.1.9080](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/tag/v0.3.1.9080) points to `ff59487250557d6c07418efc9e108741ceea7bc8` |
| R package | DESCRIPTION version `0.3.1.9080`. This rerun used Python only |
| Python distribution | `mml-clustering 0.3.1b13`, built locally from the pinned main source |
| Native implementation | Installed `mml-worker.exe`, Simple setting `SUNLouvainPath-0.1`, native tree `7802d58c1d44f983a9072d454b86911bebbddc43` |
| V3 experimental code | Commit `d6138fc9d5662400a51fc972c5dbc378f7418171` on `experiments/cross-domain-regression-v3` |

The release and main have the same `python/native/` tree. In the importable package, main reads distribution metadata for version reporting. The release wrapper contained a hard-coded settings version. The [source diff](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/compare/ff59487250557d6c07418efc9e108741ceea7bc8...2483410daa53d1ca23625c5baee610152559d36a) also includes documentation and tests. A tag, an R version, a Python distribution version and an algorithm setting describe different objects.

After fetching, local and remote main agreed. Both pre-existing worktrees were clean. V3 used a new worktree from that commit. The first two stages ran with V3 scripts in the working tree. Their computational hashes are in [run_manifest.json](results/run_manifest.json). The local code commit froze those files before the primary comparison and sensitivity runs. The manifest separately identifies the original HEAD, later stage HEADs, dirty state, runtime, data, code and executable hashes.

The production wheel was built using Python 3.12.14, setuptools 84.2.1 and wheel 0.48.0 with WinLibs GCC 14.2.0 and Boost 1.86.0. Runtime Python 3.12.7 and the 24 pinned non-MML dependencies match V2, including NumPy 1.26.4, SciPy 1.14.0, scikit-learn 1.7.2, pandas 2.2.2 and Matplotlib 3.10.7. The installed worker was checked against the local wheel and the imported Python files against source. The historical module and DLL were excluded. Worker binaries embed their build paths, so a rebuild in a different directory may yield a different binary digest. The manifest identifies the production build.

## Experimental design

**Inputs.** We divided the 64 features of all 1,797 [Digits observations](https://scikit-learn.org/stable/modules/generated/sklearn.datasets.load_digits.html) by 16. We kept all 561 published features of the [UCI HAR](https://archive.ics.uci.edu/dataset/240/human+activity+recognition+using+smartphones) test set on their original scale and in file order. The 2,947 windows cover nine test subjects disjoint from the 21 training subjects. The 10 digit and six activity labels were reserved for evaluation. Subject IDs served to check the split and construct the alternate-window subset.

**Fixed graph.** V2 ranks all other rows by squared Euclidean distance, which preserves Euclidean ordering. Numerical row ID breaks ties. With exactly k non-self neighbors per row, every off-diagonal pair with positive shared count t receives weight t/(2k − t). We removed the diagonal and used no additional pruning. At k = 20, Digits had 106,936 edges and 95 rows tied across the neighbor cutoff. HAR had 267,479 edges and no such ties. These experiments use the cross-domain convention even where a single-cell example includes self-neighbors.

**Deterministic Simple Louvain.** The old binding accepted an explicit lower limit and `max_clusters=None`. The new [public API](../../../python/src/mml_clustering/core.py) starts at zero and defaults to a cap of 101 and automatic weight handling. We set `louvain_engine="simple"`, `weights="jaccard"`, the actual k, explicit ordered cell names, `max_clusters=math.inf`, `split_points="auto"` and four workers. We passed `r_max="Inf"` for the half-line and independently passed `"6"` for the two primary closed windows. We checked the returned effective bounds, weight model, vertex order and edge count. No Seurat or Leiden processing was used.

The wrapper transfers a sparse upper triangle via files to a native executable. The old binding passed arrays via an in-process interface. Strict Jaccard encoding recovers integer overlaps for exact scoring. The [move rule](../../../docs/MATHEMATICAL_PROOF.md) visits units in increasing order of their smallest original index. A zero best gain keeps the unit in place. Tied positive gains select the smallest current destination label. Contraction orders new units by the minimum original index. Native branch scheduling, reuse of within-run decisions and integer arithmetic can differ between builds. Our comparisons cover the returned partitions and exact rational support, including decisions exactly at a breakpoint.

**Sampling.** The public Simple interface has no positive lower-bound argument. The small [point adapter](scripts/point.cpp) links the same unmodified `python/native/path.cpp` and calls `enumerate_interval_cpp` on [r,r] with the upper end included. Each call builds a fresh graph and plan, returns one membership and exact Q, and checks the point's ownership. A persistent subprocess retains the encoded input arrays only. A fingerprint prevents reuse across different graphs, names or k. No path or reference choice is consulted by [the sampler](scripts/search.py).

Each main cohort received 1 + 7 + 61 + 601 + 61 + 601 independent point calls. The fixed strategies query r = 1 or steps of 1, 0.1 and 0.01 over [0,6]. Each adaptive budget restarts with the seven integers. We bisect the widest interval with unequal endpoint memberships, preferring the smaller left endpoint. Rational widths at most 10⁻⁸ are discarded. Initial calls count toward the budget. Equal endpoint answers can conceal interior changes. The policies exhausted both budgets. Stride-2 uses the original fixed-grid replay on its freshly enumerated path.

**Blind choices.** Eligibility is applied after enumeration. For 2–101 clusters we maximize exact classical modularity Q₁, maximize full-sample Euclidean silhouette, minimize the Davies–Bouldin index and maximize the longest connected interval within the domain. We preserve separated occurrences, even when one is a singleton. Interval width is an exhaustive-path rule. The reported widths of sampled winners are post hoc annotations. The all-singleton tail has infinite width outside primary eligibility. We retained the V2 unrestricted k = 20 Q and valid silhouette analyses for all three original-order cohorts. We recomputed the full-sample scores that V2 had reused from V1.

Ties use exact equality of rational Q or width and equality of binary64 geometry scores. All tied optima are retained. The lowest canonical membership digest selects a display row. We hashed the blind choices, coverage and candidate pools before evaluation and verified the hashes before reading label values. After freezing we computed ARIs as rational functions of integer pair counts. The reference maximum minus the sampled maximum is the search gap. The sampled maximum minus the selected ARI is the selection gap. We checked their exact sum against the total gap within each matched domain.

## Validation methodology

1. **Inputs.** We verified the UCI archives and compared the bundled Digits file with the historical scikit-learn installation. We checked every graph's feature, numeric row-ID, ordered neighbor and weighted CSR fingerprints, component structure, overlap histogram and vertex map. For k = 20 we also compared saved neighbor arrays, CSR indices and weights directly. Other k values have committed complete byte digests. Seeded graph permutations are checked on both axes and inverted before comparing memberships.
2. **Partitions.** The comparator authenticates V2 matrices and candidate tables against committed hashes. It renumbers each assignment by first appearance in original sample order. A digest locates a counterpart. The decision requires elementwise equality of the full vectors plus independent checks of counts, missing and extra assignments, and exact Q. Local P numbers have no cross-run meaning.
3. **Resolution sets.** We parse endpoint strings as fractions, check unique boundary ownership and complete coverage, then coalesce connected runs for the same membership. We compare unions with endpoint flags, isolated points and infinite ends. We test the two independent V3 windows against exact intersections of the authenticated V2 paths and against their own V3 half-lines. Raw segmentation is recorded separately. Seeded probes include endpoints, interiors, all isolated points and the tails.
4. **Scientific output.** We compared query order, termination, assignment hashes, exact Q, candidate pools, scores, optima, ties, cluster counts, ARIs, gaps, confusion counts, sensitivity tables and panel sources. The local V2 per-candidate ARI tables lack independent Git hashes. Each rational ARI was reconstructed from the authenticated V2 matrix and labels before comparison. Panel c was generated afresh from the V3 HAR silhouette winner.

No tolerance was widened. We used exact arithmetic wherever available. Geometry values require absolute difference below 10⁻¹², ARI comparisons below 10⁻¹⁴, and exported gap identities at most 5 × 10⁻¹⁶ with zero relative tolerance. The original direct DB check uses 10⁻¹² and the separate scikit-learn DB check uses 10⁻⁷ because of singleton residuals. These checks never alter a selection tie. Timing and sampled memory are run-specific observations.

## Quantitative comparison

The [check ledger](results/regression_summary.csv) records 134 PASS, 0 FAIL and 4 NOT VERIFIED. It includes the checks on the two primary graphs, which were assessed before the sensitivity analyses.

| Level | PASS | FAIL | NOT VERIFIED | Evidence |
|---|---:|---:|---:|---|
| 1. Inputs | 14 | 0 | 0 | [Graph fingerprints and vertex order](results/input_comparison.csv) |
| 2. Membership and Q | 28 | 0 | 0 | [Partition comparisons](results/partition_comparison.csv) |
| 3. Exact support | 26 | 0 | 2 | [Resolution-set comparisons](results/interval_comparison.csv) |
| 4. Scientific outputs | 66 | 0 | 2 | [Selections](results/criterion_comparison.csv), [coverage](results/coverage_comparison.csv), [other scientific tables](results/science_comparison.csv) |

### Primary endpoints and sampling

Entries below are shared V2 and V3 values. Each cell counts distinct memberships within its stated domain. A closed-window partition can also occur outside the window.

| Quantity at k = 20 | Digits | HAR |
|---|---:|---:|
| Full path | 4,096 | 7,612 |
| Full path, 2–101 clusters | 587 | 1,048 |
| Closed [0,6] | 102 | 394 |
| Closed [0,6], 2–101 clusters | 101 | 393 |
| Additional distinct partitions beyond the window | 3,994 | 7,218 |
| r = 1 | 1 | 1 |
| Uniform 7 | 7 | 7 |
| Uniform 61 | 50 | 61 |
| Adaptive 61 | 48 | 59 |
| Uniform 601 | 96 | 283 |
| Adaptive 601 | 101 | 301 |

All [2,664 ordered queries](results/query_comparison.csv) matched their V2 rational resolutions, canonical membership digests and exact Q. Both 601-query methods recovered the within-window modularity, silhouette, DB and post hoc ARI optima. HAR adaptive 61 missed the highest-ARI partition. For its modularity winner, the search gap was 0.003865605 and the selection gap 0.013858268. Their exact sum corresponds to a total gap of 0.017723873.

### Full-path selections

The table reports the 2–101-cluster results. The [full precision selection table](results/criterion_selection.csv) also includes the unrestricted comparisons.

| Rule | Digits clusters | Digits score | Digits ARI | HAR clusters | HAR score | HAR ARI |
|---|---:|---:|---:|---:|---:|---:|
| Classical modularity | 12 | 0.84707546 | 0.86775404 | 14 | 0.75711284 | 0.56760180 |
| Mean silhouette | 9 | 0.18293286 | 0.73841422 | 2 | 0.47424762 | 0.33061366 |
| Davies–Bouldin | 95 | 1.73622872 | 0.23335235 | 2 | 0.85699233 | 0.33061366 |
| Longest connected interval | 11 | 0.31784894 | 0.81936003 | 3 | 0.10138756 | 0.49507776 |
| Post hoc maximum | 12 | — | 0.87475725 | 6 | — | 0.58532567 |

On Digits, changing the domain from the window to the half-line reduced the best DB index from 1.80591481 to 1.73622872. The selected count increased from 10 to 95 and the ARI decreased from 0.75036961 to 0.23335235. On HAR, the two-cluster silhouette winner placed all 1,387 walking windows and six of the 1,560 static windows in the same cluster. [Panel c](results/figure_source_data/c.csv) gives each activity's counts and percentages.

### Sensitivity and exact path evidence

| Path | Partitions | Eligible | Highest eligible ARI | Enumeration wall time (s) |
|---|---:|---:|---:|---:|
| Digits k = 10 | 3,607 | 473 | 0.886056 | 5.94 |
| Digits k = 20 | 4,096 | 587 | 0.874757 | 7.77 |
| Digits k = 30 | 4,262 | 750 | 0.857620 | 329.05 |
| HAR k = 10 | 6,714 | 885 | 0.584722 | 19.58 |
| HAR k = 20 | 7,612 | 1,048 | 0.585326 | 48.98 |
| HAR k = 30 | 7,761 | 997 | 0.618043 | 1,623.65 |
| HAR stride-2 k = 20 | 3,464 | 618 | 0.589483 | 8.39 |
| Digits seed 20261213 | 3,954 | 607 | 0.866231 | 9.43 |
| Digits seed 20261214 | 3,947 | 598 | 0.868501 | 9.25 |
| HAR seed 20261213 | 7,470 | 894 | 0.586096 | 43.04 |
| HAR seed 20261214 | 7,566 | 995 | 0.584265 | 47.21 |

Increasing k decreased attainable ARI for Digits and increased it for HAR at the three observed settings. For node order, both axes were permuted with NumPy PCG64 at k = 20, and labels were restored to original positions. As in V2, the order analysis selected by Q and width only. The [order results](results/node_order_sensitivity.csv) demonstrate substantive changes *between orders*, reproduced under both backends. HAR stride-2 retains alternate rows starting with the first row of each subject, in global file order. These 1,475 windows overlap the primary cohort. They cannot establish temporal independence or recover recording boundaries.

Across the 11 half-lines, all 60,453 path-specific assignments matched element by element. Across the two independent windows, all 496 assignments matched. The window counts overlap the half-lines. There were no missing or extra partitions, Q discrepancies, changed resolution sets, alternative internal splits or reordered segments. We checked 61,202 full-path segments, including six point intervals, 720 partitions with disconnected support and 11 unbounded tails. The windows had 537 segments and 37 partitions with disconnected support. All 226 extra probes agreed. The main HAR isolated point was exactly `18423862126907399723883102232/2351477507898687865539265475`, with both endpoints included.

The [candidate audit](results/candidate_comparison.csv) checked 18,271 silhouette and 5,358 DB values. The largest absolute difference from V2 was zero for both. All 60,453 exact per-path ARIs matched. The 140 selection rows, 60 oracle rows, 140 gap decompositions and both eight-row supplementary tables matched. The 12 [pilot checks](results/logs/pilot.csv) had maximum DB discrepancies of 1.78 × 10⁻¹⁵ against direct grouping and 9.79 × 10⁻⁹ or less against scikit-learn. [Winner checks](results/logs/delivery_checks.csv) remained within the original bounds.

All scientific fields in the 40 panel-source rows matched. We compared 10 primary [confusion tables reconstructed from memberships](results/confusion_counts.csv) and [25 archived V1 composition tables](results/confusion_comparison.csv). The combined plot and panels a–d, each in PDF, PNG and SVG, matched all 15 V2 files [byte for byte](results/figure_files.csv). The archived plot uses the placeholder name `Supplementary_Figure_Sx`.

## Execution and recovery

Windows 11, AMD Ryzen 9 9900X3D, 12 physical cores, 24 logical processors and 100,453,961,728 bytes of physical memory were recorded. At most two jobs ran concurrently, with four native path workers or one point worker per job. OpenMP, OpenBLAS, MKL and NumExpr were limited to one thread. The maximum sampled individual job-tree working set was 738.1 MiB. This excludes the orchestrator and is not a combined system peak.

The production manifest spans 2,405.51 seconds on 22 December 2026, including the final recheck. Setup and report writing are outside this interval. The main stage took 629.87 s, primary validation 5.09 s, sensitivity 1,703.47 s, combined validation and plotting 35.70 s and the independent repeat of output checks 22.21 s. The two independently enumerated windows took 0.54 s and 2.88 s. Query jobs took 211.30 s and 628.17 s. These overlap other work. Individual [stage timings](results/runtime_summary.csv) should not be summed to estimate elapsed time.

The new public worker and the experimental point process have different transfer, graph initialization and scheduling costs from the V2 DLL. At k = 30 the integer-scaled degree sum exceeds 64 bits on both inputs, invoking the multiprecision branch. Production enumeration at k = 30 took considerably longer than the V2 measurements (15.35 s and 56.73 s). Neither the observed ratio nor its cause was tested under controlled benchmarking conditions. We leave the old wrapper-specific `enumeration_s` field empty and record public-call wall time and scheduler metadata separately.

The test suite recorded 24 passes and one skip for the optional AnnData round trip. The study used SciPy CSR matrices. The production smoke test checked 22 points including 45/17. All production jobs succeeded on their first attempt. The final recheck authenticated the saved outputs, repeated the delivery tests and recomputed the comparisons without repeating the native enumeration.

## Differences and limitations

The four NOT VERIFIED entries describe missing **direct evidence**.

- Digits and HAR each lack a separate archived V2 closed-window membership matrix and interval CSV. V2's window counts and exact full-path intersection are available. The latter was compared with each independent V3 window, including the endpoint at 6.
- V2 has direct confusion counts in panel c. Standalone V2 confusion tables for all other primary choices were not archived. Reconstructed counts and the additional V1 evidence are labeled separately.
- The final manuscript, submission artwork and Supplementary Data 1 workbook were unavailable for a file-level comparison. The validation addresses the numbers and panels in the supplied archive.

These limitations leave the time, memory and final-file claims outside the scientific equivalence result. The historical comparison also relies on locally retained matrices authenticated by the V2 manifests. The public code supports a clean rerun. Full membership verification needs those matrices or a matching V2 regeneration.

## Conclusion

For the tested design, V3 reproduced the archived scientific results and all exact path objects tested. The change in Python implementation preserved the selected partitions, sampling coverage and sensitivity trends on these graphs.

## Reproduction commands

From this directory, use a new V3 home and define the builder and evidence locations as in the [setup instructions](README.md). The two commands below install the pinned packages, build from source, run the smoke and regression suites, validate the primary analysis before sensitivity, and repeat the final checks.

```powershell
.\run.ps1 setup -Builder $builder
.\run.ps1 all
```

For an existing complete V3 home, `.\run.ps1 recheck` repeats the output checks. The [run manifest](results/run_manifest.json) records the production stage sequence.

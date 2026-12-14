# Resolution coverage and partition selection in Digits and UCI HAR

[Methods and figure legends](SUPPLEMENTARY_TEXT.md) · [Reproducibility and validation](VALIDATION.md) · [Initial analysis](../README.md) · [Figure PDF](results/figures/Supplementary_Figure_Sx.pdf)

## Abstract

This study evaluated the coverage of finite resolution searches and the agreement of selected Simple Louvain partitions with reference annotations. At 20 neighbors, exhaustive enumeration on the closed interval [0, 6] yielded 102 distinct partitions for handwritten digits and 394 for smartphone activity data. A uniform grid of 601 resolutions recovered 96 and 283 partitions, respectively. Adaptive sampling at the same budget recovered 101 and 301. Both searches recovered the optima of three internal criteria in this interval. On the full nonnegative resolution path, agreement with annotations varied with the selection criterion, neighborhood size and vertex order.

![Resolution coverage, adjusted Rand index, composition of the HAR clusters and sensitivity to neighborhood size](results/figures/Supplementary_Figure_Sx.svg)

**Figure 1.** (a) Percentage of partitions recovered and number missed in [0, 6]. (b) Agreement with reference annotations for partitions selected from the full path, restricted to 2–101 clusters. Open symbols indicate retrospective maxima. (c) Distribution of each activity across the two clusters selected by silhouette. (d) Maximum attainable adjusted Rand index (ARI) at each neighborhood size. [Panel data](results/figure_source_data/) · [Individual panels](results/figures/)

## Study design

The primary cohorts comprised all 1,797 [Digits](https://scikit-learn.org/stable/modules/generated/sklearn.datasets.load_digits.html) images and 2,947 windows from nine participants in the official [UCI HAR](https://archive.ics.uci.edu/dataset/240/human+activity+recognition+using+smartphones) test set. Each cohort was clustered separately on a fixed Jaccard shared nearest neighbor graph. The primary analyses used 20 neighbors and the original sample order. The [compact Simple Louvain implementation](../../../pending/python-compact/) enumerated all cluster counts. Coverage was calculated before restricting candidate eligibility for selection.

The analysis compared uniform grids and adaptive searches at 61 and 601 queries. The adaptive procedure repeatedly bisected the widest interval whose endpoints yielded distinct partitions. Selection used internal criteria only. Reference labels were introduced after the selected partitions were recorded. ARI measured agreement with digit or activity labels in the observed cohort.

## Results

### Coverage within a fixed range

The table reports distinct partitions recovered and missed in [0, 6]. Repeated occurrences of a partition in disjoint intervals counted once.

| Search | Queries | Digits recovered | Digits missed | HAR recovered | HAR missed |
| --- | ---: | ---: | ---: | ---: | ---: |
| Fixed resolution 1 | 1 | 1 | 101 | 1 | 393 |
| Uniform, step 1 | 7 | 7 | 95 | 7 | 387 |
| Uniform, step 0.1 | 61 | 50 | 52 | 61 | 333 |
| Adaptive | 61 | 48 | 54 | 59 | 335 |
| Uniform, step 0.01 | 601 | 96 | 6 | 283 | 111 |
| Adaptive | 601 | 101 | 1 | 301 | 93 |
| Exhaustive enumeration | — | 102 | 0 | 394 | 0 |

At 61 queries, adaptive sampling recovered two fewer partitions than uniform sampling in each cohort. At 601 queries, the adaptive search recovered six Digits partitions absent from the grid and missed one grid partition. The corresponding counts for HAR were 28 and 10. Both 601-query searches attained the best classical modularity, mean silhouette width and Davies–Bouldin index among eligible partitions in [0, 6]. Both also included the partition with the highest retrospective ARI in that interval.

Extending the search to all nonnegative resolutions added 3,994 Digits partitions and 7,218 HAR partitions. The full HAR path included a 57-cluster partition attained at a single resolution near 7.84, outside the sampled range.

[Matched query budgets](results/tables/Table_Sx_a.csv) · [Coverage and optimum recovery](results/coverage_summary.csv) · [Adaptive search records](results/adaptive_search_summary.csv) · [Query sequences](results/queries/)

### Selection on the full resolution path

Of 4,096 Digits and 7,612 HAR partitions, 587 and 1,048, respectively, had 2–101 clusters. All four criteria were defined for this common set. Each gap is the difference between the maximum ARI among eligible partitions and the ARI of the selected partition.

| Criterion | Digits clusters | ARI | Gap | HAR clusters | ARI | Gap |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Classical modularity | 12 | 0.86775 | 0.00700 | 14 | 0.56760 | 0.01772 |
| Mean silhouette width | 9 | 0.73841 | 0.13634 | 2 | 0.33061 | 0.25471 |
| Davies–Bouldin index | 95 | 0.23335 | 0.64140 | 2 | 0.33061 | 0.25471 |
| Longest continuous interval | 11 | 0.81936 | 0.05540 | 3 | 0.49508 | 0.09025 |
| Retrospective maximum ARI | 12 | 0.87476 | 0 | 6 | 0.58533 | 0 |

Classical modularity yielded the smallest ARI gap in both primary cohorts. The maximum continuous interval widths were 0.31785 for Digits and 0.10139 for HAR. Across the two cohorts and four criteria, extending the upper resolution limit beyond 6 changed only the Digits Davies–Bouldin selection. The minimum index decreased from 1.8059 to 1.7362, the number of clusters increased from 10 to 95, and ARI decreased from 0.7504 to 0.2334.

In HAR, silhouette and Davies–Bouldin selected the same two clusters. All 1,387 walking windows belonged to one cluster. The other contained 1,554 of 1,560 sitting, standing and lying windows. Agreement with participant identity was low (ARI 0.00026). The selected partition distinguished locomotion from stationary postures at a coarser scale than the six activity annotations.

[Full-path results](results/tables/Table_Sx_b.csv) · [Criterion-specific selections](results/criterion_selection.csv) · [Common eligible set](results/common_valid_selection.csv) · [Activity counts](results/figure_source_data/c.csv)

### Contributions of sampling and selection to the ARI gap

The search gap measures the reduction in the maximum attainable ARI attributable to sampling. The selection gap measures the difference between this sampled maximum and the ARI of the partition selected by an internal criterion.

For HAR, the 61-query adaptive search attained a maximum ARI of 0.58146, compared with 0.58533 for exhaustive enumeration in [0, 6]. The modularity optimum had an ARI of 0.56760. The total gap of 0.01772 comprised a search gap of 0.00387 and a selection gap of 0.01386, with each term rounded independently. At 601 queries, both sampling strategies had zero search gap, while the silhouette selection gap remained 0.25471.

[Retrospective maxima](results/oracle_ari.csv) · [Gap decomposition](results/ari_gap_decomposition.csv)

### Sensitivity to graph construction, vertex order and window sampling

| Cohort | Neighbors | Edges | Intervals | Partitions | Eligible partitions | Maximum ARI | Clusters at maximum |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Digits | 10 | 50,405 | 3,627 | 3,607 | 473 | 0.88606 | 13 |
| Digits | 20 | 106,936 | 4,129 | 4,096 | 587 | 0.87476 | 12 |
| Digits | 30 | 160,293 | 4,313 | 4,262 | 750 | 0.85762 | 12 |
| HAR | 10 | 107,257 | 6,798 | 6,714 | 885 | 0.58472 | 16 |
| HAR | 20 | 267,479 | 7,703 | 7,612 | 1,048 | 0.58533 | 6 |
| HAR | 30 | 448,880 | 7,875 | 7,761 | 997 | 0.61804 | 10 |

All six graphs were connected. The maximum ARI was identical with and without the 2–101 cluster restriction in each case. Increasing the neighborhood size from 10 to 30 reduced the maximum ARI on Digits and increased it on HAR. On HAR at 10 neighbors, the longest interval selected a partition with higher ARI than modularity did (0.57756 and 0.45358, respectively).

Two permutations of the same 20-neighbor graphs yielded 3,954 and 3,947 distinct Digits partitions and 7,470 and 7,566 HAR partitions. For HAR, the ARI of the modularity optimum decreased from 0.56760 in the original order to 0.47501 and 0.46746. The corresponding retrospective maxima were 0.58533, 0.58610 and 0.58427.

Retaining alternate windows within each HAR participant yielded 1,475 observations and 3,464 distinct partitions. Silhouette and Davies–Bouldin again selected two clusters (ARI 0.32856). The ARIs for modularity and the longest interval were 0.53119 and 0.49344, respectively. The maximum attainable ARI was 0.58948.

[Neighborhood size](results/graph_sensitivity.csv) · [Vertex order](results/node_order_sensitivity.csv) · [Alternate windows](results/har_stride2_sensitivity.csv)

## Interpretation and limitations

For these graphs, incomplete coverage coexisted with recovery of all three internal score optima at 601 queries. The Digits result for Davies–Bouldin also shows that improving an internal score can reduce agreement with reference annotations. The attainable set depends on the graph, traversal order and fixed decision rules. The sampling comparison covers one adaptive heuristic, and the two permutations provide a limited assessment of order sensitivity.

The alternate-window subset shares data with the primary HAR cohort. The released features lack the recording boundaries required to establish temporal independence. ARI describes within-cohort agreement at the granularity of the recorded labels. Predictive performance on new observations was outside the study design.

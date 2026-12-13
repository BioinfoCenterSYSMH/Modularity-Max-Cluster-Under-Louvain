# Exhaustive Louvain partition enumeration beyond single-cell transcriptomics

## Supplementary Methods

We evaluated deterministic Simple Louvain on two non-transcriptomic feature matrices. We divided the 64 pixel intensities of each of 1,797 handwritten digits by 16. For Human Activity Recognition Using Smartphones (HAR), we clustered the 2,947 windows from nine official test participants together using the 561 released features at their published scale. A sensitivity analysis retained alternate windows within each participant in file order (1,475 windows). The released feature table does not identify continuous recording boundaries.

We selected the 20 nearest distinct non-self neighbors by Euclidean distance, resolving ties by original row index. Samples sharing t neighbors received weight t/(40 − t) for every positive t. We fixed vertex order and enumerated the entire non-negative resolution axis without a cluster cap. We also enumerated the closed interval [0, 6] independently. We compared partitions after renumbering clusters by first occurrence and retained exact rational endpoints and endpoint inclusion.

We queried resolution 1 and uniform grids with steps 1, 0.1 and 0.01. Our adaptive heuristic began with the seven integer resolutions. It bisected the widest interval with different endpoint partitions, breaking ties by the smaller left endpoint, until reaching 61 or 601 queries or exhausting intervals wider than 10⁻⁸. Each search used only its observed assignments. We measured coverage against all distinct partitions in the same closed interval.

Among partitions with 2–101 clusters, we independently maximized classical modularity and mean Euclidean silhouette, minimized the Davies–Bouldin index, and, for exhaustive paths, maximized the longest continuous resolution interval. Disjoint intervals contributed separately. After freezing selections, we measured agreement with digit or activity labels by the adjusted Rand index (ARI). The search gap compares the highest attainable ARIs in matching exhaustive and sampled sets. The selection gap compares the sampled maximum with the ARI of the selected partition. We also rebuilt each graph with 10 and 30 neighbors.

## Supplementary Results

At 20 neighbors, the full paths contained 4,096 Digits and 7,612 HAR partitions, including 102 and 394 within [0, 6]. With 601 queries, uniform sampling recovered 96 and 283 partitions, whereas adaptive sampling recovered 101 and 301. At 61 queries, adaptive sampling recovered two fewer partitions per cohort than uniform sampling. Both 601-query strategies recovered all three score-based optima and the highest-ARI partition in the window.

Across the full paths, modularity selected partitions with ARIs of 0.868 and 0.568, compared with attainable maxima of 0.875 and 0.585. Silhouette selected two HAR clusters that largely separated walking from static postures (ARI 0.331 against the six activities). On Digits, extending the search beyond 6 reduced the minimum Davies–Bouldin index from 1.806 to 1.736 and increased the selected cluster count from 10 to 95. Agreement with digit labels decreased from 0.750 to 0.233.

As neighborhood size increased from 10 to 30, maximum attainable ARI decreased from 0.886 to 0.858 for Digits and increased from 0.585 to 0.618 for HAR.

## Supplementary Figure Sx | Exhaustive Louvain partition enumeration beyond single-cell transcriptomics

**a**, Coverage of all distinct partitions in [0, 6] at k = 20. Parentheses give independent query counts. Each numeric column reports the percentage covered and the number missed. Blue circles denote Digits and orange squares denote HAR. **b**, ARI of partitions selected on the full non-negative path at k = 20 among candidates with 2–101 clusters. Open symbols denote post hoc maxima over that set. **c**, Row percentages of the six HAR activities in the two clusters selected by silhouette under the same eligibility rule. **d**, Highest ARI across the full path for each graph. Unrestricted and 2–101-cluster maxima coincided at all six settings. Lines join observed settings for each cohort.

## Supplementary Table Sx legend

**a**, Uniform and adaptive searches at matched budgets, with coverage calculated over all distinct partitions within [0, 6]. **b**, Cohort size, graph neighborhood size, full and eligible partition counts, selected cluster count, post hoc ARI and gap to the highest attainable ARI for each full-path criterion. The gap uses the same 2–101-cluster eligibility as selection. The machine-readable files retain unrounded values.

## Suggested Discussion paragraph

Exhaustive enumeration makes it possible to distinguish losses due to finite sampling from differences between a selection criterion and the reference annotation. In both cohorts, hundreds of queries still left attainable partitions unobserved, yet the finer grid recovered the best-scoring candidates in the specified window. Extending the resolution range sometimes improved an internal score while reducing agreement with labels. The HAR example illustrates how an internally coherent partition can capture a coarser distinction than the recorded activities. These observations depend on graph construction and deterministic traversal order. They concern clustering within the observed cohorts and provide no estimate of predictive performance on new observations.

# Resolution sampling in Digits and UCI HAR

[简体中文](README.zh-CN.md) · [MML overview](../../README.md) · [Coverage data](coverage.csv) · [Selection data](selection.csv)

The study compared uniform and adaptive resolution sampling with exhaustive Simple Louvain enumeration on two datasets. The analysis included 1,797 handwritten digit images from [Digits](https://scikit-learn.org/stable/modules/generated/sklearn.datasets.load_digits.html) and 2,947 smartphone sensor windows from nine participants in the [UCI HAR](https://archive.ics.uci.edu/dataset/240/human+activity+recognition+using+smartphones) test set. For each dataset, the Jaccard shared nearest neighbor graph (20 neighbors) and vertex order were held fixed.

## Coverage in the interval [0, 6]

The table counts distinct partitions across all cluster counts. Each uniform grid included both endpoints. Adaptive sampling began at the seven integer resolutions and repeatedly bisected the widest interval whose endpoint partitions differed.

| Search method | Queries | Digits | UCI HAR |
| --- | ---: | ---: | ---: |
| Uniform, step 0.1 | 61 | 50 | 61 |
| Adaptive | 61 | 48 | 59 |
| Uniform, step 0.01 | 601 | 96 | 283 |
| Adaptive | 601 | 101 | 301 |
| Exhaustive enumeration | — | **102** | **394** |

Reducing the grid step from 0.1 to 0.01 recovered 46 additional partitions on Digits and 222 on HAR. The finer grid missed 6 and 111 partitions, respectively. Among partitions with 2–101 clusters in this interval, both 601-query searches recovered the optima of classical modularity, mean silhouette width and the Davies–Bouldin index.

## Selection on the full resolution path

Enumeration across all nonnegative resolutions yielded 4,096 partitions on Digits and 7,612 on HAR. Of these, 587 and 1,048 had 2–101 clusters and were eligible for selection. Reference labels were used after selection to measure agreement by the adjusted Rand index (ARI).

![Partition coverage, agreement with reference labels, activity composition and sensitivity to neighborhood size](overview.svg)

**Figure 1.** (a) Percentage of partitions recovered and number missed in [0, 6]. (b) ARI for four selection criteria on the full path. Open symbols denote the maximum ARI among eligible partitions. (c) Distribution of HAR activities across the two clusters selected by silhouette. (d) Maximum attainable ARI at 10, 20 and 30 neighbors.

On HAR, the two clusters selected by silhouette largely separated walking from stationary postures. Their ARI against the six activity labels was 0.3306, compared with 0.5676 for the 14 clusters selected by modularity. These values describe agreement within the observed cohort.

## Sources and reproducibility

The V2 study used the compact Simple Louvain implementation archived with the experiment.

[Full report](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/blob/2be95096b9f7df3f5ee70e468c0753d0891918b0/experiments/cross_domain/v2/README.md) · [Methods and code](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/tree/2be95096b9f7df3f5ee70e468c0753d0891918b0/experiments/cross_domain/v2) · [Figure data](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/tree/2be95096b9f7df3f5ee70e468c0753d0891918b0/experiments/cross_domain/v2/results/figure_source_data) · [Validation](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/blob/2be95096b9f7df3f5ee70e468c0753d0891918b0/experiments/cross_domain/v2/VALIDATION.md)

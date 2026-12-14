# Supplementary methods for the Digits and UCI HAR analyses

[Study results](README.md) · [Analysis specification](configs/design.json) · [Computational validation](VALIDATION.md)

## Data and preprocessing

The Digits dataset comprised all 1,797 images returned by scikit-learn's [`load_digits`](https://scikit-learn.org/stable/modules/generated/sklearn.datasets.load_digits.html). The 64 pixel intensities of each 8 × 8 image were divided by 16. The [UCI Human Activity Recognition Using Smartphones dataset](https://archive.ics.uci.edu/dataset/240/human+activity+recognition+using+smartphones) contributed 2,947 test windows from nine participants. The analysis used the 561 published features at their released scale. The 21 training participants and nine test participants were disjoint.

For the alternate-window sensitivity analysis, rows 1, 3, 5, … were retained within each test participant in file order. The resulting 1,475 windows were restored to their original global order before graph construction. The released tables lack continuous recording boundaries.

## Graph construction and enumeration

For each sample, all other samples were ordered by squared Euclidean distance and then by original numeric row index. The first *k* samples formed the neighborhood. Sparse multiplication of the binary neighbor incidence matrix by its transpose gave the number of shared neighbors *t* for each pair. Every off-diagonal pair with positive overlap received Jaccard weight *t* / (2*k* − *t*). The primary analysis used *k* = 20.

The [compact Simple Louvain implementation](../../../pending/python-compact/) enumerated the full nonnegative resolution path with strict Jaccard encoding, fixed traversal and no cluster cap. Independent enumerations covered the closed interval [0, 6] for both primary cohorts. Interval endpoints were stored as rational numbers with separate inclusion flags. Each membership vector was mapped to original sample order and its clusters renumbered in order of first appearance. Distinct vectors defined distinct partitions, including partitions attained only at a single resolution. Partition identifiers are local to each path.

## Finite resolution searches

The comparison included a single query at resolution 1, uniform grids with steps 1, 0.1 and 0.01, and adaptive searches with budgets of 61 and 601 queries. Uniform grids included 0 and 6. Each adaptive search began with the seven integer resolutions from 0 through 6. Among intervals wider than 10⁻⁸ with different endpoint partitions, the procedure bisected the widest interval at its exact rational midpoint. The smaller left endpoint resolved width ties. The initial queries counted toward the budget.

Each search used a separate set of single-point evaluations. The adaptive procedure used only previously observed memberships. An interval with identical endpoint partitions may contain unobserved interior changes. Coverage was the number of distinct sampled partitions divided by the number attained anywhere in [0, 6], before filtering by cluster count. The alternate-window analysis used exact replay of the original uniform grids.

## Partition selection

The primary analysis considered partitions with 2–101 clusters. For each candidate set, the following rules were applied independently.

- **Classical modularity.** The maximum Newman–Girvan modularity was determined from exact rational scores under a common reference definition.
- **Mean silhouette width.** Euclidean distances in the preprocessed feature space were used for all samples. The mean was maximized, with a contribution of zero for singleton observations.
- **Davies–Bouldin index.** Within-cluster scatter was the mean Euclidean distance to the centroid. For each cluster, the maximum ratio of summed scatter to centroid separation was taken over all other clusters. The mean of these maxima was minimized. Coincident centroids and globally zero scatter were flagged as degenerate.
- **Longest continuous interval.** For each partition, contiguous occurrences were joined after intersection with the target domain. The maximum width of a single connected interval determined the score. Disjoint widths were evaluated separately. This criterion was restricted to exhaustive paths. The infinite tail consisted entirely of singleton clusters and fell outside the primary eligibility range.

All tied optima were retained. The smallest SHA-256 digest of canonical membership determined the representative partition. Interval annotations for sampled partitions were added after the search. A secondary analysis repeated the original modularity and silhouette comparisons without the 101-cluster cap.

## External agreement

Selections were recorded and hashed before digit or activity labels entered the evaluation. The adjusted Rand index (ARI) was computed from integer contingency-table pair counts. For a sampled set *S* and the corresponding exhaustive set *E*, let *M*(*A*) denote the maximum observed ARI over the eligible partitions in *A*. For the selected partition *p* in *S*, the decomposition is

$$
M(E) - \mathrm{ARI}(p) = \underbrace{M(E) - M(S)}_{\text{search gap}} + \underbrace{M(S) - \mathrm{ARI}(p)}_{\text{selection gap}}.
$$

The same graph, traversal, resolution domain and eligibility rule defined both sets. The retrospective maximum is conditional on those choices.

## Sensitivity analyses

Graphs were rebuilt with 10 and 30 neighbors using the original order. For the order analysis, two PCG64 permutations (seeds 20261213 and 20261214) were applied to both axes of each 20-neighbor graph. Inverse permutation restored the original adjacency matrix. Membership vectors were returned to original order before comparison. The order analysis evaluated modularity, interval width and retrospective ARI maxima. A separate analysis used the alternate-window HAR subset at 20 neighbors.

## Figure and table legends

**[Figure 1](results/figures/Supplementary_Figure_Sx.pdf).** (a) Coverage of distinct partitions in [0, 6] at 20 neighbors. Parentheses indicate query counts. The numeric columns report percentage recovered and number missed. Blue circles denote Digits and orange squares denote HAR. (b) ARI for each full-path selection among partitions with 2–101 clusters. Open symbols denote retrospective maxima. (c) Within-activity percentages of HAR windows assigned to each of the two clusters selected by silhouette. (d) Maximum attainable ARI on each full path. Lines connect observed neighborhood sizes.

**[Table A](results/tables/Table_Sx_a.csv).** Coverage for uniform and adaptive sampling at matched budgets. The denominator includes all distinct partitions in [0, 6].

**[Table B](results/tables/Table_Sx_b.csv).** Cohort size, neighborhood size, full and eligible partition counts, selected cluster counts, ARI and gap to the maximum ARI over eligible partitions. Machine-readable values retain the precision of the original exports.

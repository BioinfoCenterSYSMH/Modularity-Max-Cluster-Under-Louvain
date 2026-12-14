# Prespecified protocol for the initial cross-domain analysis

This English translation documents the protocol fixed on 9 December 2026 before evaluation against the reference labels. The [original record at commit 68be999](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/blob/68be999368a162466dd4ae6e06f6a01d0b9805e7/experiments/cross_domain/protocol.md) establishes the prespecified design. The implementation baseline was `fb96d0a29d23d68305b22c8b011fe0129a3cd66d`, using the 9044 Simple Louvain kernel in `pending/python-compact`. Input order, vertex traversal, move rules and tie resolution were fixed.

## Cohorts and preprocessing

Digits comprises all 1,797 observations returned by `load_digits`. Original zero-based row indices identify observations. Each of the 64 pixel intensities is divided by 16.

The UCI HAR analysis retains the official split and checks that the 21 training and nine test participants are disjoint. The 2,947 test windows are clustered jointly using all 561 features at their released scale. The alternate-window analysis retains rows 1, 3, 5, … within each participant in file order, restores global row order and rebuilds the graph. Participant IDs are used for split verification and subsampling before evaluation. The feature tables lack recording boundaries, so temporal overlap may persist in the subset.

## Graph construction and enumeration

All non-self neighbors are ranked by double-precision squared Euclidean distance, with numeric sample ID resolving ties across the entire candidate set. The first 20 distinct neighbors define each row of a binary incidence matrix. Multiplication by its transpose gives the number of shared neighbors *t*. Every off-diagonal pair with *t* > 0 receives weight *t* / (40 − *t*). Checks cover neighborhood size, self-exclusion, symmetry and exact Jaccard encoding. SHA-256 digests identify row order, features, neighbor indices and the compressed sparse row graph.

Enumeration uses strict Jaccard weights, `k=20`, `max_clusters=None`, `lower="0"`, `r_max="Inf"` and automatic subdivision. Cohorts run serially. Complete paths use four native workers, with one thread each for BLAS and OpenMP. Independent point queries use one worker and include Python graph validation, native preparation, classical modularity and construction of the returned tables.

## Resolution sampling and comparison

The reference queries comprise resolution 1 and the inclusive grids on [0, 6] with steps of 1, 0.1 and 0.01 (7, 61 and 601 points). Each grid is evaluated independently, including resolutions shared across grids. Replay uses rational arithmetic and respects open, closed and singleton intervals. The denominator for coverage is the number of distinct membership vectors attained in [0, 6]. Counts for all nonnegative resolutions are reported separately.

Cluster IDs are assigned from zero in order of first appearance. The canonical vectors use little-endian 32-bit integers. Membership comparisons use the vectors directly, with SHA-256 digests recorded for identification.

## Scoring and external evaluation

The primary criterion is mean silhouette width in the preprocessed feature space, using Euclidean distances to all members of each cluster. A singleton observation or one with both within-cluster and nearest-cluster mean distances equal to zero contributes zero. Eligible partitions have 2 to *n* − 1 clusters.

A pilot on an unlabeled graph checks the implementation. Before enumeration, a timing pilot with deterministic synthetic memberships and precomputed distances estimates the cost of scoring 5 × *n* partitions. A projection above 300 seconds triggers a fixed sample of 256 focal rows drawn without replacement using PCG64 with seed 20261209. The sorted focal rows are shared across partitions and search methods, with distances evaluated against the full cohort. The resulting score is designated an estimate. The scoring mode and row identifiers are recorded before enumeration, independently of the observed partition count.

Classical modularity is retained as an exact rational value for each partition. The maximum double-precision silhouette and maximum exact modularity are selected separately. Ties are resolved by the lexicographically smallest canonical membership digest. Both selections are frozen before calculation of digit or activity ARI, participant ARI for HAR and the maximum attainable digit or activity ARI for each candidate set.

Cluster composition is reported as counts. For Digits, comparisons between distinct grid and exact selections display the eight lowest sample IDs whose sets of cluster peers differ, with the image and both cluster IDs. Full-path selections provide an additional comparison.

## Resource measurements

Each cohort has limits of one hour, 12 GiB of process-tree resident memory and 8 GiB of temporary storage. The monitor samples the Python process, observable children and dedicated temporary directory every 0.25 seconds. Native workers execute within the Python process. Windows peak working set is recorded separately. A limit violation retains the completed outputs and identifies the interrupted stage.

Timing records distinguish graph construction, native enumeration, modularity calculation, transfer and table construction, silhouette scoring, interval replay and independent queries. Download, compilation and plotting times are excluded from enumeration. Inference is restricted to the observed graphs and fixed Simple Louvain rules.

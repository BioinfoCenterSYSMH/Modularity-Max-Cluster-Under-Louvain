# HESC partitions scored under five criteria

**English** · [简体中文](methods.zh-CN.md)

How does the score affect your choice of clusters? MML found 975 ways to group 498 cells from a human embryonic stem cell differentiation study. **P6 (8 clusters)** has the highest mean silhouette and classical modularity. **P8 (9 clusters)** agrees most closely with the nine reference classes. Compare their cell labels in [winning-memberships.csv](winning-memberships.csv).

## Rank the 975 partitions

Download [partition-scores.csv](partition-scores.csv) and run either example in its folder. Both show the top three partitions by mean silhouette without installing extra packages. Higher scores are better for all five criteria. Each example skips rows with a missing score only for the criterion you choose.

### R

```r
scores <- read.csv("partition-scores.csv")
metric <- "silhouette_mean"
ranked <- order(scores[[metric]], decreasing = TRUE, na.last = NA)
scores[head(ranked, 3), c("partition", "n_clusters", metric)]
```

### Python

```python
import csv

metric = "silhouette_mean"
with open("partition-scores.csv", encoding="utf-8", newline="") as f:
    rows = [row for row in csv.DictReader(f) if row[metric]]
rows.sort(key=lambda row: float(row[metric]), reverse=True)
for row in rows[:3]:
    print(row["partition"], row["n_clusters"], row[metric])
```

You should see **P6, P5, P11** in that order. P6 has a mean silhouette of 0.521489. Change `metric` to `"ARI_reference"`, `"classical_Q"`, `"rogue_weighted_mean"` or `"sccaf_accuracy"` to compare other rankings. Only ARI needs the reference classes. The examples sort before rounding. When scores tie for first place, all tied partitions are winners.

## Each criterion measures a different property

- **ROGUE measures within-cluster expression purity.** Each of the 498 cells was matched to its sequencing run in SRP073808. For each gene and cell we used the recount3 default read-count estimate, which divides gene base coverage by the library’s average mapped length and rounds to the nearest integer. This yields 63,856 GENCODE v26 gene rows. We ran the authors’ ROGUE implementation with the full-length platform setting ($K=500$) and its default minimum of ten cells per cluster. All cells were pooled as a single sample. Our score for a partition is the cell-count-weighted mean of its cluster purities, with a finite score required for every cluster. 60 partitions received a score. As an input-scale sensitivity analysis, applying the same aggregation to the deposited TPM expression values selected P60 (20 clusters, 0.991770). The CSV records this separately as `rogue_TPM_sensitivity`. [Cell-to-run mapping](cell-runs.tsv) · [recount3 count transformation](https://research.libd.org/recount3/reference/compute_read_counts.html) · [ROGUE paper](https://doi.org/10.1038/s41467-020-16904-3)
- **SCCAF measures how accurately held-out cell labels can be predicted.** We used the authors’ `self_projection` function from SCCAF 0.0.10 and the Seurat RNA data layer (24,789 genes, log-normalized at a scale factor of 10,000 from the deposited expression abundances). We used L1 logistic regression with the default classifier settings and three stratified 50:50 train/test splits with seeds 1, 2 and 3. The score is mean test accuracy. Each cluster must occur in both halves of each split. All 73 eligible partitions were evaluated. P1 achieved 249 correct predictions out of 249 in each split. Its three groups contain all 51 H7hESC cells, all 55 LatM (lateral mesoderm) cells, and the 392 cells from the other seven reference classes, respectively. This measures how well the expression data predict the candidate partition’s own labels. [SCCAF paper](https://doi.org/10.1038/s41592-020-0825-9) · [Software](https://pypi.org/project/SCCAF/0.0.10/)
- **Silhouette measures separation in the graph-building space.** We computed the mean of the standard cell-level silhouette widths from Euclidean distances in the ten principal components used to build the original SNN, assigning zero width to singletons. The eligible domain is 2 through 497 clusters, covering 974 candidates. [Original PC coordinates](hesc-pca.csv) · [R implementation](https://stat.ethz.ch/R-manual/R-devel/library/cluster/html/silhouette.html) · [Rousseeuw, 1987](https://doi.org/10.1016/0377-0427%2887%2990125-7)
- **ARI measures agreement with the nine original labels.** We scored each partition against the nine reference classes using the adjusted Rand index. **Classical modularity** uses the original SNN and a common scoring resolution of 1. Both measures cover all 975 partitions. The R package stores exact modularity as a fraction. [Data source](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE85066)

## Reproducing the results

[Install MML for R](../../README.md) and run the commands below from `docs/hesc` in a local copy of this repository. The graph and labels bundled with MML 0.3.1.9080 are identical to those used in the original analysis. Each column of the label matrix assigns every cell to a cluster for one partition. [The data loader](hesc_data.R) checks the SHA-256 digest of each input it reads.

### Recalculate mean silhouette locally

With the R package `cluster` installed, run

```sh
Rscript score_silhouette.R hesc-pca.csv silhouette_scores.csv
```

Compare `mean_silhouette_width` in the output with `silhouette_mean` in the score table, matching by `partition`. With MML 0.3.1.9080, all 974 defined scores agreed to within 10⁻¹². In P975 every cell forms its own cluster, so both tables leave that score blank.

### Recalculate ROGUE and SCCAF from expression data

The preparation scripts download and verify the original expression inputs for ROGUE and SCCAF. [HESC expression object](https://github.com/BioinfoCenterSYSMH/SUN-Project/blob/fce0623bb02f3e6292a9421c0af23acfc6a0abc7/data/hesc_demo.rda)

```r
install.packages(c("data.table", "digest", "dplyr", "R.utils", "remotes", "tibble"))
remotes::install_github("PaulingLiu/ROGUE@6e1c8f9ee419c8c323ce9816841f78545dc17bf9")
```

```sh
Rscript prepare_rogue.R rogue_input cell-runs.tsv
Rscript score_rogue.R rogue_input/hesc_recount3_read_estimates.rds rogue_scores.csv

Rscript prepare_sccaf.R sccaf_input
python -m pip install numpy==1.26.4 scipy==1.14.0 scikit-learn==1.4.2
python -m pip download --no-deps --dest deps SCCAF==0.0.10
python score_sccaf.py --data sccaf_input --deps deps --workers 2
```

The score CSV gives one row per partition. A blank score and its status identify a candidate outside that metric’s scoring domain. The three `sccaf_correct_seed*` columns give correct predictions out of 249 per split. `first_r_lower` is the exact lower endpoint of the partition’s first interval. `first_r_included` records whether the partition is attained at that endpoint.

[R package used for the original analysis (v0.3.0)](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/tag/v0.3.0)

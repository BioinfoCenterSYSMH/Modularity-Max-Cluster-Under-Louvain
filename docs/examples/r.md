# Cluster 498 cells with MML and Seurat in R

[简体中文](r.zh-CN.md) · [MML home](../../README.md) · [Same example in Python](python.md) · [Full script](first-run.R)

Which cells split apart when you go from eight to nine clusters? Start with a shared nearest neighbor (SNN) graph, let MML list the possible clusterings, choose one by modularity and compare the two on a plot.

[Install](#install) · [Run the script](#run) · [Plot](#plot) · [Choose a metric](#geometry) · [Save time](#limits) · [Seurat Louvain and Leiden](#seurat) · [Use your data](#own)

<a id="install"></a>

## Install MML for R

We tested the full example on Windows 11 x64 with R 4.6.2, MML 0.3.1.9080, SeuratObject 5.4.0, Seurat 6.0.1, clusterCrit 1.3.0 and cluster 2.1.8.3. The prebuilt Windows package works without Rtools. RStudio is optional.

Expand **one** method and run its commands in the R console. Choose a CRAN mirror if prompted. For the [homepage check](https://bioinfocentersysmh.github.io/Modularity-Max-Cluster-Under-Louvain/?code=r#code), MML and its runtime dependencies, including SeuratObject, are sufficient. After installation, run `library(MML)` to confirm that the package loads.

<details>
<summary>Windows x64 with R 4.6.x · Install the prebuilt package</summary>

```r
install.packages(c("digest", "filelock", "Matrix", "parallelly",
                   "Rcpp", "SeuratObject", "withr"))
# url is a string containing the release download address.
url <- "https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/download/v0.3.1.9080"
install.packages(paste0(url, "/MML_0.3.1.9080.zip"),
                 repos = NULL, type = "win.binary")
```

</details>

<details>
<summary>macOS, Linux or Windows with a C++17 compiler · Install from source</summary>

Use R 4.2 or later. You need the Xcode Command Line Tools on macOS, a C++17 toolchain on Linux or the matching version of Rtools on Windows.

```r
install.packages("remotes")
remotes::install_github(
  "BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain",
  ref = "v0.3.1.9080", subdir = "MML", upgrade = "never"
)
```

</details>

**For the plots and scores in this tutorial**, add these packages. Check that R can load them, even if the installation command finished without an error.

```r
install.packages(c("Seurat", "clusterCrit", "cluster"))
packages <- c("MML", "Seurat", "clusterCrit", "cluster")
loaded <- vapply(packages, requireNamespace, logical(1), quietly = TRUE)
print(loaded)
stopifnot(all(loaded))
```

Expect `TRUE` for all four packages. If one fails, try `library(Seurat)` with the affected package name to see the error.

Even if all four checks pass, read the installation warnings for failed dependency downloads. For example, if the download of `utf8` timed out, run `options(timeout = 300)` and `install.packages("utf8")` in R. Retry any package that failed because of it, then rerun the check starting at `packages <-`. For MML itself, repeat the selected installation method above.

<a id="run"></a>

## Run the full example

First [install MML, Seurat, clusterCrit and cluster](#install). Create an empty folder separate from any Python run. Open [first-run.R](first-run.R), choose **Download raw file** on GitHub and save the script there. Open a terminal in that folder and use the same R installation as above.

```sh
Rscript first-run.R
```

If `Rscript` is unavailable in your terminal, open R or RStudio, set the working directory to the script folder, check `getwd()` and run `source("first-run.R", encoding = "UTF-8")`.

The script downloads the data from GitHub on each run. Expect **975 clusterings in 992 intervals**, two plots (`mml-P6.png` and `mml-P8.png`) and a count of **20 cells** moving from group 7 to group 9. The script saves the images in the current folder and continues through the scoring and algorithm examples. It keeps any existing PNGs with those names. Use a new folder for fresh plots.

**To work step by step**, run the numbered sections in one R session. The `text` blocks show the expected output. A leading `[1]` marks the position of the first item on that line.

## 1. Open the example and check the graph

The [example file](../hesc/README.md) contains a graph for clustering, ten principal components for scoring and UMAP coordinates for plotting. In R, `<-` saves the value on the right under the name on the left. `readRDS()` opens the downloaded file. The code checks the [file version and checksum](../hesc/README.md#checksums) before loading it.

```r
library(Seurat)
library(MML)

# url and path are strings giving the download address and a temporary file.
url <- "https://raw.githubusercontent.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/9b553c25c2057c2d5b9ffee9b991c1ead2575253/docs/hesc/hesc.rds"
path <- tempfile(fileext = ".rds")
download.file(url, path, mode = "wb", quiet = TRUE)
# expected is the SHA-256 string for this file. Check it before loading.
expected <- "f91ce558b11f5e15e03001556028b973bbb7ed6f95dfafbe7512c375db82a78c"
if (digest::digest(file = path, algo = "sha256") != expected) {
  stop("The file does not match the tutorial. Download it again.")
}

# hesc is a Seurat object containing the cells, graph and coordinates.
hesc <- readRDS(path)
print(Graphs(hesc))
print(dim(hesc[["RNA_snn"]]))
```

```text
[1] "RNA_snn"
[1] 498 498
```

The graph is called `RNA_snn`. Its 498 rows and 498 columns refer to the same cells. Each entry describes how strongly a pair of cells is connected through shared neighbors.

## 2. Run `EnumerateLouvain()` and open the results

Give MML the Seurat object `hesc` and the graph name. This graph was built with `k = 20` neighbors per cell. `weights = "jaccard"` checks the edge weights against that neighbor count. Set both limits to infinity to search all nonnegative resolutions and keep all cluster counts with Simple Louvain.

```r
# clustered is a Seurat object with MML results added.
clustered <- EnumerateLouvain(
  object = hesc, graph = "RNA_snn", k = 20,
  weights = "jaccard", r_max = Inf, max_clusters = Inf
)

# fit is a list containing four data frames and a list of settings.
fit <- MMLResults(clustered)
print(names(fit))
# scores has one row per clustering. intervals has one per resolution interval.
print(nrow(fit$scores))
print(nrow(fit$intervals))
```

```text
[1] "partitions"     "intervals"      "scores"         "recommendation"
[5] "settings"
[1] 975
[1] 992
```

`EnumerateLouvain()` returns a Seurat object. `MMLResults()` extracts a **list** called `fit`. Use `$` to open an entry. We found **975 different clusterings in 992 intervals**. A clustering can occur in several intervals.

| Open | Type | What it tells you |
| --- | --- | --- |
| `fit$scores` | data frame | One row per clustering, with its cluster count and score |
| `fit$partitions` | data frame | One row per cell, with one label column per clustering |
| `fit$intervals` | data frame | Which resolutions give each clustering |
| `fit$recommendation` | data frame | A top-scoring solution and a resolution that produces it |
| `fit$settings` | list | The graph, neighbor count and other settings |

## 3. Pick a clustering by modularity

Use `head()` to preview six rows. Read the `partition` column for the solution ID and `n_clusters` for the number of groups.

```r
# scores is a data frame with four columns from fit$scores.
scores <- fit$scores[c("partition", "n_clusters", "modularity", "is_max")]
print(head(scores))
```

```text
  partition n_clusters modularity is_max
1        P1          3  0.3610027  FALSE
2        P2          4  0.6680509  FALSE
3        P3          5  0.7347710  FALSE
4        P4          6  0.8108841  FALSE
5        P5          7  0.8425100  FALSE
6        P6          8  0.8633487   TRUE
```

**P6 is the sixth solution and contains eight clusters.** Its `is_max` flag means that its classical modularity is highest across all 975 solutions. Use `subset(scores, is_max)` to see every winner, including ties, even when the winner falls outside the preview.

```r
# Select the first maximum of classical modularity Q, here P6.
chosen <- scores$partition[scores$is_max][1]
# fit$partitions is a data frame. Each row is a cell, each P column a clustering.
print(head(fit$partitions[chosen], 5))
```

```text
                        P6
D2_25somitomere.p9c5r3   1
H7hESC.p7c8r3            2
D2_25somitomere.p9c10r6  3
Sclerotome.p2c2r2        4
DLL1PXM.p8c11r8          1
```

Each name identifies one cell. The first two cells belong to clusters 1 and 2 in P6. You can use these labels directly. To check the exact resolution intervals for P6, run `subset(fit$intervals, partition == chosen)`.

<a id="plot"></a>

## 4. Plot your chosen clustering with `DimPlot()`

Take the column named by `chosen`. Match each label by cell name so that it goes to the right cell even if the rows move. Save the result as `mml_group`. The numbers below count cells in clusters 1 through 8.

```r
# labels is an integer vector named by cell, with one cluster number per cell.
labels <- setNames(fit$partitions[[chosen]], fit$partitions$cell)
# mml_group is a factor. Match by cell name and treat cluster numbers as categories.
clustered$mml_group <- factor(labels[colnames(clustered)])
print(table(clustered$mml_group))

# colors is a character vector of colors for clusters 1 to 9 in this example.
colors <- c("#33A02C", "#6A3D9A", "#A6CEE3", "#E31A1C", "#B2DF8A",
          "#FB9A99", "#1F78B4", "#B15928", "#FF7F00")
if (nlevels(clustered$mml_group) > length(colors)) colors <- NULL

# Save a PNG and return the plot. Use print(p) to view it in RStudio.
save_umap <- function(column, title) {
  p <- DimPlot(clustered, reduction = "umap", group.by = column,
               cols = colors, pt.size = 0.9, stroke.size = 0) + ggplot2::ggtitle(title)
  output <- paste0("mml-", title, ".png")
  if (file.exists(output)) {
    cat("Kept existing", output, "\n")
  } else {
    ggplot2::ggsave(output, plot = p, width = 7, height = 6, dpi = 180, bg = "white")
    cat("Saved", output, "\n")
  }
  invisible(p)
}

p <- save_umap("mml_group", chosen)
```

```text
 1  2  3  4  5  6  7  8
68 51 75 62 68 55 83 36
Saved mml-P6.png
```

Group 7 contains **83 cells**. To see where they go in P8, keep the graph and UMAP fixed and use a second column of labels.

**Why P8?** Classical modularity (Q) measures how much stronger the connections within groups are than expected by chance. It selects P6. The adjusted Rand index (ARI) measures agreement with the nine reference classes. In the `ARI_reference` column of the [score table](../hesc/partition-scores.csv), P8 ranks first (0.973899). P6 scores 0.930963. The script plots P8 based on this ranking and counts the cells that change groups. It does not recalculate ARI. [Scoring methods and data sources](../hesc/methods.md)

```r
# P8 has the highest reference ARI in docs/hesc/methods.md. This script does not compute ARI.
pair <- fit$partitions[c("cell", "P6", "P8")]
labels8 <- setNames(pair$P8, pair$cell)
clustered$mml_P8 <- factor(labels8[colnames(clustered)])
p8 <- save_umap("mml_P8", "P8")

# Count cells in P6 group 7 by their group in P8.
in7 <- pair$P6 == 7
stayed <- sum(in7 & pair$P8 == 7)
moved <- sum(in7 & pair$P8 == 9)
cat(sprintf("Highest Q: %s (%.6f)\n", chosen, max(scores$modularity)))
cat(sprintf("P6 group 7 (%d cells) -> P8 group 7: %d, group 9: %d\n", sum(in7), stayed, moved))
cat(sprintf("Changed labels: %d of %d\n", sum(pair$P6 != pair$P8), nrow(pair)))
```

```text
Saved mml-P8.png
Highest Q: P6 (0.863349)
P6 group 7 (83 cells) -> P8 group 7: 63, group 9: 20
Changed labels: 20 of 498
```

| P6 · 8 clusters | P8 · 9 clusters |
| --- | --- |
| ![P6 shows 83 cells in blue in cluster 7](../hesc/seurat-p6.png) | ![P8 assigns 20 of these cells to the orange cluster 9](../hesc/seurat-p8.png) |

**UMAP of the same 498 cells.** Each dot represents a cell. The axes give its two UMAP coordinates and color indicates its cluster. Look at the upper left. Of the 83 cells in cluster 7 in P6, 63 stay blue and 20 form the orange cluster 9 in P8. All other clusters keep their members. [Code for the panel layout](../hesc/plot.R)

<a id="geometry"></a>

## 5. Choose a clustering with clusterCrit

How well separated are the clusters? Pass the **same cell coordinates** and **one column of cluster labels at a time** to [clusterCrit](https://cran.r-project.org/package=clusterCrit). MML has already done the clustering. We measure distances in the ten principal components used to build the graph. The UMAP is for display.

### Decide which solutions to compare

Suppose you expect at most 12 groups. Keep candidates with 2 to 12 groups for this exercise. Adjust those limits to your question. The scores below require at least two clusters and fewer clusters than cells.

```r
# x is a numeric matrix of 10 PC coordinates per cell, in membership table order.
x <- Embeddings(clustered, "pca")[fit$partitions$cell, 1:10, drop = FALSE]
# candidates is a data frame of the clusterings you want to compare.
candidates <- subset(scores, n_clusters >= 2 & n_clusters <= 12)
print(nrow(candidates))
stopifnot(nrow(candidates) > 0)
```

```text
[1] 27
```

These **27 candidates** come from the original 975. Filtering here saves scoring time. To reduce the search itself, [set limits before running MML](#limits).

### Score each candidate once

| Value of `metric` | What it rewards | Best value |
| --- | --- | --- |
| `"CH"` · Calinski–Harabasz | Large variation between clusters relative to variation inside them | Highest |
| `"DB"` · Davies–Bouldin | Compact clusters separated from their closest rivals | Lowest |
| `"silhouette"` · Mean silhouette | Cells closer to their own cluster than to the nearest alternative | Highest |
| `"Dunn"` · Dunn | The smallest gap between clusters relative to the widest cluster | Highest |

`clusterCrit::intCriteria()` computes three scores at once. For the mean silhouette, we average the individual cell widths from `cluster::silhouette()` to match the [score table](../hesc/methods.md) and Python. See `clusterCrit::getCriteriaNames(TRUE)` for more options.

```r
# distances is a dist object. Reuse the same cell distances for every clustering.
distances <- dist(x)
# rows is a list. The loop adds a one-row data frame for each candidate.
rows <- list()
for (id in candidates$partition) {
  # id is a string such as "P6". groups is the corresponding integer vector.
  groups <- as.integer(factor(fit$partitions[[id]]))
  # values is a named list of three scores returned by clusterCrit.
  values <- clusterCrit::intCriteria(
    x, groups, c("Calinski_Harabasz", "Davies_Bouldin", "Dunn")
  )
  rows[[id]] <- data.frame(
    partition = id, CH = values$calinski_harabasz,
    DB = values$davies_bouldin, Dunn = values$dunn,
    silhouette = mean(cluster::silhouette(groups, distances)[, "sil_width"])
  )
}
# geometry is a data frame with one row per candidate and one column per score.
geometry <- do.call(rbind, rows)
print(head(geometry))
```

```text
   partition        CH        DB       Dunn silhouette
P1        P1  67.42277 1.1321140 0.07774863  0.2100899
P2        P2  86.40834 1.4999003 0.07774863  0.2990345
P3        P3  87.31581 1.3398735 0.05970839  0.2948742
P4        P4 120.43651 1.1158908 0.05661575  0.4094027
P5        P5 147.71610 0.9159436 0.06590519  0.4674895
P6        P6 172.76000 0.8098999 0.06590519  0.5214890
```

### Change one line to choose your metric

Start with `"CH"`. To switch scores, change only `metric` and rerun this block. Compare the original scores before rounding.

```r
# metric is a string. Try "CH", "DB", "Dunn" or "silhouette".
metric <- "CH"
# valid is a data frame containing only finite scores for this metric.
valid <- geometry[is.finite(geometry[[metric]]), ]
stopifnot(nrow(valid) > 0)
# best is a number. Only DB is minimized among these four metrics.
best <- if (metric == "DB") min(valid[[metric]]) else max(valid[[metric]])
# winners is a data frame that includes all ties.
winners <- valid[valid[[metric]] == best, ]
print(winners$partition)
# With a single winner, use its ID for plotting.
if (nrow(winners) == 1) chosen <- winners$partition[1]
```

```text
[1] "P6"
```

CH selects **P6**. Run only the first code block of [step 4](#plot) with the updated `chosen`. If there is a tie, set `chosen` to each winning ID in turn to compare them. Try `"Dunn"` to see P1 and P2 tie.

**Try a different question.** If you expect exactly nine clusters, replace `n_clusters >= 2 & n_clusters <= 12` with `n_clusters == 9` and repeat step 5. Six clusterings qualify. CH chooses P11 and DB chooses P7. Check the cells and markers where they disagree.

**Why set a range?** Across all 974 solutions with 2 to 497 clusters, DB favors P974. Of its 497 clusters, 496 contain a single cell. A low DB score alone cannot tell you whether these are meaningful cell types.

<a id="limits"></a>

## 6. Reduce the search time

Search up to resolution 1, keep at most eight clusters and use up to two workers. The range message confirms the limit.

```r
# small is a Seurat object containing the limited search.
small <- EnumerateLouvain(
  object = hesc, graph = "RNA_snn", k = 20, weights = "jaccard",
  r_max = 1, max_clusters = 8, workers = 2
)
print(nrow(MMLResults(small)$scores))
```

```text
[1] 6
```

Six solutions remain, including P6. You lose P8 because it requires a higher resolution and nine clusters. A lower `r_max` shortens the search. A lower `max_clusters` can also save work in Simple Louvain. The default cap is 101. In some Seurat modes, the cap filters results after the search.

<a id="seurat"></a>

## 7. Use Seurat Louvain or Leiden

The algorithm numbers here follow Seurat 5.5. MML runs the algorithms. Seurat 6.0.1 was used for plotting in our test. **You can leave `resolution` out.** Here `r_max = 1` searches the entire range from 0 through 1 to keep the example short. Omit `r_max` to search all nonnegative resolutions with these settings. Set `max_clusters` to `Inf` to remove the default cap.

### Louvain

Use algorithm 1 for Louvain or 2 for Louvain with multilevel refinement.

```r
# lou_obj is a Seurat object. seurat.control is a list of algorithm settings.
lou_obj <- EnumerateLouvain(
  object = hesc, graph = "RNA_snn", k = 20, weights = "jaccard",
  r_max = 1, workers = 2, louvain_engine = "seurat",
  seurat.control = list(algorithm = 1)
)
# lou is a list. Its scores data frame has one row per clustering.
lou <- MMLResults(lou_obj)
print(nrow(lou$scores))
print(subset(lou$scores, is_max, select = c(partition, n_clusters, modularity)))
```

```text
[1] 6
  partition n_clusters modularity
6        P6          8  0.8633487
```

### Leiden

Keep the graph and search range fixed and change the algorithm to 4.

```r
# lei_obj is a Seurat object. seurat.control is a list of algorithm settings.
lei_obj <- EnumerateLouvain(
  object = hesc, graph = "RNA_snn", k = 20, weights = "jaccard",
  r_max = 1, workers = 2, louvain_engine = "seurat",
  seurat.control = list(algorithm = 4)
)
# lei is a list. Its scores data frame has one row per clustering.
lei <- MMLResults(lei_obj)
print(nrow(lei$scores))
print(subset(lei$scores, is_max, select = c(partition, n_clusters, modularity)))
```

```text
[1] 7
  partition n_clusters modularity
7        P7          8  0.8633487
```

Louvain found six solutions and Leiden found seven. Their modularity winners are P6 and P7 respectively. Each run numbers its own results. To plot the Leiden winner, set `fit <- lei` and `chosen <- "P7"` and repeat only the first code block of [step 4](#plot).

<details>
<summary>Which Seurat settings should I match?</summary>

- **Louvain** · Use the same SNN, cell order, seed, starts, iteration limit and singleton handling. The usual modularity function covers all nonnegative resolutions. Seurat's second modularity function is limited to [0, 1].
- **Leiden** · Algorithm 4 follows Seurat 5.5's `leidenbase` modularity route (RBConfiguration). Each positive SNN entry becomes a directed unit edge. The reported classical modularity uses the weighted graph without self-loops. The igraph backend and CPM are outside this model.

MML uses exact arithmetic. Near a tie, Seurat's floating-point calculation can choose a different group. Each run assigns its own partition IDs. Compare cell memberships across runs.

</details>

<a id="own"></a>

## Use your own data

Use the first code block of [step 4](#plot) to save your chosen partition. Skip the second block, which compares P6 and P8 on this specific example. Each run assigns its own IDs.

Replace `hesc` with the Seurat object returned by `FindNeighbors()`. Check `Graphs()` and use your own `k.param` as `k`. The plot needs a saved `umap` reduction. For scoring, select the PCs you actually used to build your graph. Remove `cols = colors` to let Seurat choose a palette for a different number of groups.

[Use your own graph](../../MML/README.md#7-use-your-own-data--换成自己的数据) · [Extra practice with 80 built-in cells](../../MML/README.md) · [Example data](../hesc/README.md)

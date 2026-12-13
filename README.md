# MML

**English** · [简体中文](README.zh-CN.md)　|　[Start with R](#r) · [Start with Python](#python) · [Proofs and runtime](#proofs-and-runtime) · [Downloads](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/latest)

## Tired of tuning the clustering resolution in single-cell RNA-seq?

Your markers suggest a small subtype. You try `resolution = 0.1, 0.2, …, 1` in Seurat. At one setting the cells merge into a larger group. At the next, they split across several clusters. Did you miss a useful grouping in between?

Trying `0.05, 0.10, 0.15, …, 1` doubles the number of runs. How small should the step be? And why stop at 1?

Consider the **498 cells** in MML’s human embryonic stem cell differentiation example. We kept the shared nearest neighbor (SNN) graph and the Simple Louvain algorithm fixed.

| Resolutions tested | Distinct clusterings |
| --- | ---: |
| 0.1, 0.2, …, 1 | 1 |
| 0.05, 0.10, …, 1 | 2 |
| Every resolution from 0 to 1 | **6** |
| Every nonnegative resolution, all cluster counts | **975** |

Both grids miss a five-cluster solution that appears near `0.012`. The clustering that best matches the nine reference classes appears around `2.9`. [Reproduce the comparison](docs/grid.md)

## Find the candidates, then choose among them

**MML lists every distinct clustering the selected algorithm can return as the resolution changes.** Start with the SNN graph that Seurat passes to `FindClusters()`. Keep the graph, cell order, algorithm settings and random seed fixed. MML gives you the assignment of each cell and the exact resolution ranges that produce it, including results that occur at a single point.

For the Louvain models [described below](#proofs-and-runtime), MML can cover $0 \le r < \infty$ in polynomial time. The 975 results above come from Simple Louvain with no cluster cap. By default MML keeps solutions with at most 101 clusters. Both examples below explicitly lift that cap.

Choose a score that reflects your question. MML computes **classical modularity** for each candidate. You can also use the memberships to calculate silhouette width or the Dunn index in a chosen embedding, apply CDI to expression counts, or score how well a set of markers separates the groups. Check the preferred direction of each score and inspect the leading candidates.

In the 498-cell example, modularity favors **8 clusters**. Agreement with the reference labels favors **9**. [Compare the scores and cell assignments](docs/hesc/methods.md)

## R

**Goal** Start with 80 blood cells and give each one a cluster label. The example comes with `SeuratObject`, a package that MML installs for you. [Complete R script](docs/examples/first-run.R) · [R guide](MML/README.md)

### Install MML once

Click to expand **one** installation method for MML 0.3.1.9080. Paste the commands into the R console in RStudio or R. Run the numbered steps below in the same session. Copy just the code, then compare what appears in your console with the output shown below it. The `[1]` at the start of an output line marks the position of the first item on that line.

<details>
<summary>Windows x64 with R 4.6.x · Install the prebuilt package</summary>

```r
install.packages(c("digest", "filelock", "Matrix", "parallelly",
                   "Rcpp", "SeuratObject", "withr"))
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

### 1. Check what goes into MML

A Seurat object holds your cells, measurements and analysis results together. Here `pbmc` is the name we give that object. In R, `<-` saves the result on the right under the name on the left. `library(MML)` loads MML. The `::` operator tells R which package to look in.

```r
library(MML)
pbmc <- SeuratObject::pbmc_small
SeuratObject::Graphs(pbmc)
dim(pbmc[["RNA_snn"]])
```

```text
[1] "RNA_snn"
[1] 80 80
```

`Graphs()` lists the graphs inside `pbmc`. Here there is one, named `RNA_snn`. `dim()` shows its size. Its 80 rows and 80 columns refer to the same 80 cells. Each entry describes how strongly two cells are connected through shared neighbors.

Already using Seurat? Start with the object returned by `FindNeighbors()`, just before you would normally run `FindClusters()`. If you only have a gene-by-cell count matrix, [prepare a graph first](MML/README.md#7-use-your-own-data--换成自己的数据).

### 2. Run `EnumerateLouvain()` and open the results

We will keep the graph fixed and let Simple Louvain search all nonnegative resolutions. This graph was built with **30 neighbors per cell**. That is what `k = 30` means. MML will find the number of clusters for each solution.

```r
clustered <- EnumerateLouvain(
  object = pbmc,
  graph = "RNA_snn",
  k = 30,
  weights = "jaccard",
  r_max = Inf,
  max_clusters = Inf
)

fit <- MMLResults(clustered)
names(fit)
```

```text
[1] "partitions"     "intervals"      "scores"         "recommendation"
[5] "settings"
```

- `object` supplies the Seurat object. `graph` selects the graph by name. For your own data, set `k` to the `k.param` you used in `FindNeighbors()`.
- `weights = "jaccard"` checks that the edge weights agree with that neighbor count. The default `"auto"` mode may approximate weights.
- `r_max` limits the resolution and `max_clusters` limits the number of groups. `Inf` removes a limit. Omitting `max_clusters` keeps up to 101 groups.

**What is `fit`?** `EnumerateLouvain()` returns a Seurat object with the results inside it. We saved it as `clustered` so `pbmc` stays unchanged. `MMLResults(clustered)` pulls the results out as an R list. We called that list `fit`. `names(fit)` lists its entries. The `$` sign opens one of them.

| Open | What you will find |
| --- | --- |
| `fit$scores` | One row per distinct clustering, with its cluster count and modularity |
| `fit$partitions` | One row per cell, with a column of labels for each clustering |
| `fit$intervals` | The resolution ranges where each clustering occurs |
| `fit$recommendation` | A top-scoring clustering and a resolution that produces it |
| `fit$settings` | The graph, neighbor count and other settings used in this run |

`nrow()` counts rows. How many clusterings did we find?

```r
nrow(fit$scores)
nrow(fit$intervals)
```

```text
[1] 111
[1] 117
```

There are **111 different clusterings in 117 intervals**. The same clustering can appear in more than one interval.

### 3. Choose a clustering

For this example, choose the highest classical modularity. The first line keeps four columns so the table fits on screen. `head()` previews the first six rows.

```r
scores <- fit$scores[c("partition", "n_clusters", "modularity", "is_max")]
head(scores)
```

```text
  partition n_clusters modularity is_max
1        P1          1  0.0000000  FALSE
2        P2          2  0.1115973  FALSE
3        P3          2  0.1176605  FALSE
4        P4          2  0.1200138  FALSE
5        P5          2  0.1396039  FALSE
6        P6          3  0.1433019   TRUE
```

Read the last row of this preview. **P6 is the sixth clustering and has three clusters.** Its `is_max` value is `TRUE` because its modularity is highest across all 111 candidates. On another dataset the winner might be farther down the table. Use `subset(scores, is_max)` to see every winner, including ties.

Which resolution gives P6? **1 works.** P6 occurs between about 0.94283 and 1.04152. [Read the exact interval and its endpoints](MML/README.md#which-resolutions-produce-p6--什么分辨率会得到-p6).

### 4. Give each cell a label

Take column `P6` from the membership table. The names on the left identify cells. The numbers on the right are their cluster labels.

```r
head(fit$partitions["P6"], 5)
```

```text
               P6
ATGCCAGAACGACT  1
CATGGCCTGTGCAT  1
GAACCTGATGAACC  1
TGACTGGATTCTCA  1
AGTCAGACTGCACA  1
```

The cells are still in their original order in this example. Save these labels in a new column called `mml_group`. `table()` counts the cells in each group.

```r
clustered$mml_group <- fit$partitions$P6
table(clustered$mml_group)
```

```text
 1  2  3
36 19 25
```

Groups 1, 2 and 3 contain **36, 19 and 25 cells**. You can now use `mml_group` to compare marker expression across the groups. Assigning cell types still requires biological evidence. For your own data, [match labels by cell name](MML/README.md#4-save-the-labels--把分群写回-seurat).

<details>
<summary>How can I run a smaller search on my own data?</summary>

Keep at most three clusters, stop at resolution 1 and use two workers. The message about the range [0, 1] confirms the limit.

```r
small <- EnumerateLouvain(
  object = pbmc, graph = "RNA_snn", k = 30, weights = "jaccard",
  r_max = 1, max_clusters = 3, workers = 2
)
nrow(MMLResults(small)$scores)
```

```text
[1] 6
```

Here six candidates remain. A lower `r_max` shortens the range. A lower `max_clusters` can also let Simple skip work. Only impose a limit if you are comfortable excluding solutions beyond it.

</details>

<details>
<summary>How do I use Seurat Louvain or Leiden in R?</summary>

Keep the same 80 cells and choose the algorithm you would use in Seurat 5.5. **You can leave the resolution unspecified.** MML searches all nonnegative resolutions and returns the different clusterings. The default limit of 101 clusters includes every possibility for 80 cells.

**Louvain** uses `algorithm = 1`. Choose `2` for Louvain with multilevel refinement.

```r
lou_obj <- EnumerateLouvain(
  object = pbmc, graph = "RNA_snn", k = 30,
  louvain_engine = "seurat",
  seurat.control = list(algorithm = 1)
)
lou <- MMLResults(lou_obj)
nrow(lou$scores)
subset(lou$scores, is_max, select = c(partition, n_clusters, modularity))
```

```text
[1] 73
  partition n_clusters modularity
3        P3          3  0.1433019
```

The first number counts all 73 clusterings. The table shows the highest modularity among them. P3 has three clusters.

**Leiden** uses `algorithm = 4`. Change just the algorithm and repeat the same steps.

```r
lei_obj <- EnumerateLouvain(
  object = pbmc, graph = "RNA_snn", k = 30,
  louvain_engine = "seurat",
  seurat.control = list(algorithm = 4)
)
lei <- MMLResults(lei_obj)
nrow(lei$scores)
subset(lei$scores, is_max, select = c(partition, n_clusters, modularity))
```

```text
[1] 373
    partition n_clusters modularity
365      P365          2  0.1344452
```

Leiden found 373 clusterings. P365 has the highest modularity and divides the cells into two groups. To see the labels, run `head(lei$partitions["P365"])`. The numbers after P identify solutions within each run.

</details>

## Python

**Goal** Find out whether two ways of splitting ten cells into three clusters put the same cells together. You can start here without running the R example. [Complete Python script](docs/examples/first-run.py) · [Python and AnnData guide](python/README.md)

### Install the Python package once

Use Python 3.10+ on Windows x64 or Linux x86-64 (glibc 2.28+). Run this in a **terminal** such as PowerShell. It installs `mml-clustering` 0.3.1b13, which runs independently of R. [Other installation options](python/README.md)

```sh
python -m pip install -r https://raw.githubusercontent.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/v0.3.1.9080/python/wheels.txt
```

### 1. Load a graph

Now open a Python notebook or type `python` in the terminal. Run the following blocks in order. `load_example()` only loads the data. The three names on the left hold the graph, cell names and number of neighbors used to build the graph.

```python
from mml_clustering import load_example, enumerate_louvain

snn, cells, k = load_example("ten_cells")
print(snn.shape)
print(cells[:3])
print(k)
```

```text
(10, 10)
['cell1', 'cell2', 'cell3']
3
```

`snn` is a 10 × 10 matrix. Each row and column represents one cell. `cells[:3]` shows the first three names in that order. Each cell had three neighbors when the graph was built.

### 2. Run `enumerate_louvain()`

Pass the matrix and cell names in matching order. `weights="jaccard"` checks that the graph weights are consistent with the neighbor count. In `k=k`, the left side names the argument and the right side uses the value 3 we just loaded. The two `float("inf")` values allow all nonnegative resolutions and all cluster counts.

```python
fit = enumerate_louvain(
    snn,
    cell_names=cells,
    k=k,
    weights="jaccard",
    r_max=float("inf"),
    max_clusters=float("inf"),
)
print(type(fit).__name__)
print(len(fit.scores))
```

```text
MMLResult
12
```

Python returns an `MMLResult` directly. We named it `fit`. A dot opens one part of the result. `fit.scores` is a table with one row per clustering, so `len(fit.scores)` tells us there are **12 candidates**.

### 3. Find out which solution scores highest and where it occurs

`print()` displays a result and `.head()` previews the first five rows. The leftmost numbers start at zero. Use the IDs in `partition` to look up the same solution in other tables.

```python
print(fit.scores.head())
```

```text
  partition  n_clusters  modularity modularity_exact  is_max
0        P1           1    0.000000                0   False
1        P2           2    0.388889             7/18   False
2        P3           2    0.373952       4907/13122   False
3        P4           3    0.405807        1775/4374   False
4        P5           3    0.409160       5369/13122    True
```

P4 and P5 both have three clusters. P5 has the highest modularity (`is_max` is `True`). `modularity_exact` gives the same score as a fraction. Look up P5 in the interval table.

```python
print(fit.intervals.head())
```

```text
  partition    lower    upper  lower_closed  upper_closed  n_clusters
0        P1        0      2/9          True         False           1
1        P2      2/9  162/371          True         False           2
2        P3  162/371  729/938          True         False           2
3        P4  729/938    81/92          True         False           3
4        P5    81/92  243/136          True         False           3
```

Read the P5 row from left to right. It starts at `81/92` and ends at `243/136`. A `True` flag includes that endpoint, so P5 occurs for **81/92 ≤ r < 243/136**. You can use `r = 1` to get it. `fit.recommendation` gives a representative solution and resolution. `fit.settings` records the run parameters.

### 4. Compare individual cells

Choose the P4 and P5 columns of `fit.partitions` and display eight rows.

```python
print(fit.partitions[["P4", "P5"]].head(8))
```

```text
       P4  P5
cell1   1   1
cell2   1   1
cell3   1   1
cell4   1   1
cell5   2   2
cell6   2   2
cell7   3   2
cell8   3   3
```

Look at **cell7**. In P4 it belongs with cell8. In P5 it belongs with cell6. The cluster count alone would hide this difference.

To keep P5 and count the cells in each cluster, run the following.

```python
labels = fit.partitions["P5"]
print(labels.value_counts().sort_index())
```

```text
P5
1    4
2    3
3    3
Name: count, dtype: int64
```

The groups have 4, 3 and 3 cells. To analyze your own data, replace `snn` with a symmetric cell-by-cell graph, `cells` with the matching names and `k` with the neighbor count used to build that graph. The [Python guide](python/README.md) shows how to save them to a CSV file, use your own SciPy matrix or add them to an AnnData object.

<details>
<summary>How do I limit the search in Python?</summary>

```python
small = enumerate_louvain(
    snn, cell_names=cells, k=k, weights="jaccard",
    r_max=1, max_clusters=3, workers=2,
)
print(len(small.scores))
```

```text
5
```

This searches from 0 through 1, keeps solutions with at most three clusters and uses up to two workers. A message about the range [0, 1] confirms the limit. Lowering `r_max` shortens the search. Lowering `max_clusters` can also save work in Simple. The Python Seurat engine uses it to filter results.

</details>

<details>
<summary>How do I use Seurat Louvain or Leiden in Python?</summary>

Use the same ten-cell graph. Choose an algorithm and let MML search all nonnegative resolutions. The first line of output counts the solutions. The table shows every solution with the highest modularity.

**Louvain** uses algorithm 1. Choose 2 for multilevel refinement.

```python
louvain = enumerate_louvain(
    snn, cell_names=cells, k=k,
    louvain_engine="seurat",
    seurat_control={"algorithm": 1},
)
print(len(louvain.scores))
print(louvain.scores.loc[louvain.scores["is_max"]])
```

```text
8
  partition  n_clusters  modularity modularity_exact  is_max
3        P4           3     0.40916       5369/13122    True
```

**Leiden** uses algorithm 4.

```python
leiden = enumerate_louvain(
    snn, cell_names=cells, k=k,
    louvain_engine="seurat",
    seurat_control={"algorithm": 4},
)
print(len(leiden.scores))
print(leiden.scores.loc[leiden.scores["is_max"]])
```

```text
7
  partition  n_clusters  modularity modularity_exact  is_max
3        P4           3     0.40916       5369/13122    True
4        P5           3     0.40916       5369/13122    True
```

Louvain found eight solutions and Leiden found seven. Leiden has two winners with the same modularity. Run `print(leiden.partitions[["P4", "P5"]])` to compare their cell labels.

</details>

<details>
<summary>Which Seurat settings should I match?</summary>

- **Louvain** · Use the same SNN, cell order, seed, starts, iteration limit and singleton handling. The usual modularity function covers all nonnegative resolutions. Seurat's second modularity function is limited to [0, 1].
- **Leiden** · Algorithm 4 follows Seurat 5.5's `leidenbase` modularity route (RBConfiguration). Each positive SNN entry becomes a directed unit edge. The reported classical modularity uses the weighted graph without self-loops. The igraph backend and CPM are outside this model.

MML uses exact arithmetic. Near a tie, Seurat's floating-point calculation can choose a different group. Each run assigns its own partition IDs. Compare cell memberships across runs.

</details>

## Proofs and runtime

**How can a finite search cover a continuous range?** When a cell compares two groups, each score is a straight line in the resolution. The preferred group can change where the lines cross. MML checks the crossing itself and the ranges on either side. In the ten-cell Python example, P8 occurs only at the exact fraction 45/17. A grid with step 0.05 misses it even if you search through 3. [Check P8](python/README.md#4-find-the-resolutions-for-a-clustering)

For Jaccard SNN graphs with a fixed neighbor count, the proofs bound both the number of possible crossings and the work between them by polynomials in the number of cells. Fix the ordering and tie rules, and for Seurat Louvain also fix the random seed, number of starts and iteration limit. The bounds describe the reference algorithms. Runtime on a particular graph depends on the search limits and the decisions that change.

[Simple Louvain proof](docs/MATHEMATICAL_PROOF.md) · [Seurat Louvain proof](docs/seurat/POLYNOMIAL.md) · [Lean proofs and Leiden model](proofs/README.md)

![MML runtime for 1,000 to 40,000 fibroblasts under four search settings](docs/benchmarks/runtime.en.png)

**How much time do the limits save?** On 40,000 cells, the full search averaged **5 h 40 min**. Keeping at most 101 clusters reduced the mean to **1 h 6 min**. Searching only through resolution 1 took **2 min 31 s** and excluded all results found only above 1.

MML Simple Louvain ran with eight workers on five SNN graphs per size from the [fibroblast atlas](https://doi.org/10.1038/s41586-021-03549-5). Times start after graph loading. Points show means and bars show one standard deviation. Both axes are logarithmic. [Measurements and settings](docs/benchmarks/README.md)

## Authors

[Junbo Wang](mailto:1124315977@qq.com) · [Guobin Li](mailto:434471183@qq.com) · [Jianyou Liao](mailto:liaojy3@mail.sysu.edu.cn)

All three authors take joint responsibility for the reported results. The manuscript is in preparation. Please contact the authors before citing this work.

[Get help](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/issues) · [Repository license](LICENSE) · [R license](MML/inst/COPYING) · [Python license](python/COPYING)

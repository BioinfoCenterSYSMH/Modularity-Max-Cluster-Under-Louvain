# MML for R

[Installation and examples](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain#r) · [中文安装与示例](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/blob/main/README.zh-CN.md#r) · [Package downloads](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/latest)

**Extra practice with 80 cells.** Once MML is installed, you can run steps 1–6 without downloading any data. For the example with a UMAP plot, start with the [498-cell walkthrough](../docs/examples/r.md).

**用 80 个细胞练习分群。** 装好 MML 就能直接做第 1 到第 6 步，无需另外下载数据。想看看分群结果画在 UMAP 上是什么样子？可以先看[用 498 个细胞画图的例子](../docs/examples/r.zh-CN.md)。

**Which cells belong together?** Start with 80 blood cells, find the different ways Louvain can group them, then save one grouping in Seurat. Run the R blocks in order after installing MML. The example data come with `SeuratObject`, a dependency of MML.

**哪些细胞会分到一起？** 我们用 `SeuratObject` 包自带的 80 个血细胞，看看 Louvain 能给出哪些分群方案，再选一个，把每个细胞的群号保存到 Seurat 对象里。安装 MML 时会一并装好 `SeuratObject`，下面的 R 代码按顺序运行即可。

## 1. Inspect the input · 看看输入是什么

```r
library(MML)
# pbmc is a Seurat object with 80 cells and their SNN graph.
# pbmc 是一个 Seurat 对象，包含 80 个细胞和它们的 SNN 图。
pbmc <- SeuratObject::pbmc_small
# Graphs() lists graph names. [[ ]] retrieves one graph by name.
# 先用 Graphs() 查看图名，再用双中括号 [[ ]] 按名称取出这张图。
SeuratObject::Graphs(pbmc)
dim(pbmc[["RNA_snn"]])
```

```text
[1] "RNA_snn"
[1] 80 80
```

`<-` saves a value under a name. Here `pbmc` is a Seurat object. `Graphs(pbmc)` lists its graphs. The shared nearest neighbor (SNN) graph `RNA_snn` has one row and one column per cell. Each entry tells us how much the neighborhoods of two cells overlap. MML needs this graph inside a Seurat object. A matrix of gene counts alone cannot tell it which graph to use.

在 R 里，`<-` 把右边的值赋给左边的变量。这里的 `pbmc` 是一个 Seurat 对象。用 `Graphs(pbmc)` 查看图名，结果里只有一个 `RNA_snn`，就是我们要用的共享近邻图（SNN）。为什么是 80 行、80 列？因为行和列对应的都是这 80 个细胞。每个数值反映一对细胞的近邻有多少重叠。传给 MML 的 Seurat 对象里要有这张图，只有基因表达计数矩阵还不够。

This example records the original neighbor count in its command history. The name `BuildSNN.RNA.pca` is specific to this dataset.

建图时，每个细胞取了多少个近邻？这份数据保留了建图的操作记录，可以从中查到。换成自己的数据时，记录名可能和这里的 `BuildSNN.RNA.pca` 不一样。

```r
SeuratObject::Command(pbmc, "BuildSNN.RNA.pca", value = "k.param")
```

```text
[1] 30
```

## 2. Run the search · 运行核心函数

```r
# clustered is a Seurat object with the MML results attached.
# clustered 也是 Seurat 对象，比 pbmc 多了这次的 MML 结果。
clustered <- EnumerateLouvain(
  object = pbmc,
  graph = "RNA_snn",
  k = 30,
  weights = "jaccard",
  r_max = Inf,
  max_clusters = Inf
)
```

| Argument · 参数 | What it controls · 作用 |
| --- | --- |
| `object` | The Seurat object containing the graph. 包含 SNN 图的 Seurat 对象。 |
| `graph` | The name returned by `Graphs()`. 要用的图名，可以用 `Graphs()` 查看。 |
| `k` | Number of neighbors used to build the graph. 建图时给每个细胞选的近邻数。最终分成几群由算法决定。 |
| `weights = "jaccard"` | Check that the weights match the stated neighbor count. 检查图上的权重是否符合这个近邻数对应的 Jaccard 相似度。 |
| `r_max = Inf` | Search all nonnegative resolutions. 从 0 开始，不设分辨率上限。 |
| `max_clusters = Inf` | Keep every cluster count. The default cap is 101. 不限制群数。省略这个参数时，只保留群数不超过 101 的方案。 |

`EnumerateLouvain()` uses Simple Louvain by default. It returns a Seurat object with the results attached. Read them from **`clustered`**, the returned object. The original `pbmc` is still available for other runs.

`EnumerateLouvain()` 默认使用 Simple Louvain。算完后，结果就保存在它返回的 Seurat 对象 **`clustered`** 里。想换一组参数再试试，仍可以用原来的 `pbmc`。

```r
# fit is a list of four result tables and the settings for this run.
# fit 是列表，里面有四个数据框和本次运行的参数设置。
fit <- MMLResults(clustered)
class(clustered)[1]
class(fit)
names(fit)
```

```text
[1] "Seurat"
[1] "list"
[1] "partitions"     "intervals"      "scores"         "recommendation"
[5] "settings"
```

`fit` is the name we gave to a list of four tables and the run settings. Use `$` to open one part. For example, `fit$scores` opens the score table. `head()` previews its first six rows.

输出里的 `"list"` 告诉我们，`fit` 是一个列表。前四项都是数据框，最后一项 `settings` 记录这次用了哪些参数。要看其中一项，用 `$` 就行。比如 `fit$scores` 取出评分表，再用 `head()` 看前六行。

## 3. Read the results · 读懂结果

### Which grouping scores highest? · 哪个方案得分最高？

```r
# fit$scores is a data frame with one row per clustering.
# fit$scores 是评分表（data.frame），每行对应一种分群方案。
nrow(fit$scores)
head(fit$scores[c("partition", "n_clusters", "modularity", "is_max")])
```

```text
[1] 111
  partition n_clusters modularity is_max
1        P1          1  0.0000000  FALSE
2        P2          2  0.1115973  FALSE
3        P3          2  0.1176605  FALSE
4        P4          2  0.1200138  FALSE
5        P5          2  0.1396039  FALSE
6        P6          3  0.1433019   TRUE
```

Each row represents a different way of grouping the same cells. `P6` means *the sixth grouping*. It contains **three clusters**. `is_max` marks all candidates with the highest classical modularity. Use `subset()` to find them across all 111 rows, even if the winner falls outside the preview.

看上面预览的最后一行。`P6` 是**第六种方案**，具体分了几群要看 `n_clusters` 这一列，这里是**三群**。`is_max` 为 `TRUE`，说明它的经典模块度最高。换一批细胞，最高分未必出现在前六行。用下面的 `subset()` 从全部 111 种方案里找，就能把并列最高分的方案也找出来。

```r
subset(fit$scores, is_max, select = c(partition, n_clusters, modularity))
```

```text
  partition n_clusters modularity
6        P6          3  0.1433019
```

### Which cells are together? · 每个细胞分到了哪一群？

```r
# fit$partitions is a data frame of cell IDs and cluster labels.
# fit$partitions 是分群表（data.frame），每行对应一个细胞。
head(fit$partitions[c("cell", "P5", "P6")], 3)
table(P5 = fit$partitions$P5, P6 = fit$partitions$P6)
```

```text
                         cell P5 P6
ATGCCAGAACGACT ATGCCAGAACGACT  1  1
CATGGCCTGTGCAT CATGGCCTGTGCAT  1  1
GAACCTGATGAACC GAACCTGATGAACC  1  1
   P6
P5   1  2  3
  1 36  5  0
  2  0 14 25
```

Each row of `partitions` is one cell. The first three cells stay together. To compare **all** cells, read the first row of the second table. Of the 41 cells grouped together in P5's first cluster, 36 remain together in P6 and five join 14 other cells. The numbers identifying clusters are local to each grouping.

第一张表里，细胞名看起来出现了两次。左边是 R 显示的行名，右边是 `cell` 列。前三个细胞在 P5 和 P6 里都分在一起。那其余细胞呢？看第二张表的第一行，P5 的第 1 群有 41 个细胞。换成 P6，36 个仍在一起，另 5 个和原来第 2 群里的 14 个细胞分到了一起。每种方案都从头给各群编号，比较时要看群里有哪些细胞。

### Which resolutions produce P6? · 什么分辨率会得到 P6？

`intervals` gives the lower and upper endpoints of each range as exact fractions. The same clustering can occur in several ranges, so the 111 clusterings cover 117 intervals. The block below converts the long fractions into rounded numbers for display. The original values in `fit` stay exact.

一种分群方案可能在几个不同的分辨率区间里出现，所以这里共有 111 种方案，却有 117 个区间。`fit$intervals` 用分数准确地记录了每个区间的左右端点。下面先复制一份区间表，再把分数换成小数，读起来方便些。`fit` 里的原值不会变。

```r
# decimal() converts fraction strings to numbers for display.
# decimal 是个辅助函数，能把写成字符串的分数换算成小数。
decimal <- function(x) {
  vapply(strsplit(x, "/", fixed = TRUE), function(parts) {
    if (length(parts) == 1) return(as.numeric(parts[1]))
    as.numeric(parts[1]) / as.numeric(parts[2])
  }, numeric(1))
}

# ranges copies the fit$intervals data frame, one row per range.
# ranges 是区间表 fit$intervals 的副本（data.frame），每行对应一个分辨率区间。
ranges <- fit$intervals
ranges$lower <- round(decimal(ranges$lower), 5)
ranges$upper <- round(decimal(ranges$upper), 5)
nrow(ranges)
head(ranges)
```

```text
[1] 117
  partition   lower   upper lower_closed upper_closed n_clusters
1        P1 0.00000 0.72301         TRUE        FALSE          1
2        P2 0.72301 0.73448         TRUE         TRUE          2
3        P3 0.73448 0.79300        FALSE         TRUE          2
4        P4 0.79300 0.90696        FALSE         TRUE          2
5        P5 0.90696 0.94283        FALSE         TRUE          2
6        P6 0.94283 1.04152        FALSE        FALSE          3
```

`TRUE` includes the corresponding endpoint. P6 occurs between approximately 0.94283 and 1.04152, with **both endpoints excluded**. Resolution 1 is inside this interval. Use the exact fractions in `fit$intervals` for boundary comparisons.

看 P6 这一行，`lower_closed` 和 `upper_closed` 都是 `FALSE`，说明**左右端点都不包含在区间内**。如果是 `TRUE`，就包含相应的端点。两端的分辨率约为 0.94283 和 1.04152，分辨率取 1 就能得到 P6。要判断某个值是否恰好落在端点上，请用 `fit$intervals` 里的精确分数。

### Why does the recommendation show NA? · 为什么推荐值是 NA？

```r
# rec is the one-row fit$recommendation data frame.
# rec 就是推荐表 fit$recommendation（data.frame），只有一行。
rec <- fit$recommendation
head(rec[c("status", "recommended_resolution", "representative_partition")])
decimal(rec$representative_resolution)
```

```text
        status recommended_resolution representative_partition
1 open_infimum                   <NA>                       P6
[1] 0.9921733
```

P6 excludes its left endpoint. For any resolution inside the interval, a slightly smaller one still gives P6. There is no smallest one, so `recommended_resolution` is `NA`. Use `rec$representative_resolution` for an exact value inside the interval. You can also use the labels directly without rerunning Louvain.

我们已经知道分辨率取 1 能得到 P6，为什么 `recommended_resolution` 还是 `NA`？这一列要找的是能得到 P6 的**最小**分辨率。P6 对应的区间不含左端点，所以无论选区间里的哪个值，总能找到一个稍小的值，同样得到 P6。要找一个可用的分辨率，看 `rec$representative_resolution` 就行。它存的是精确分数，换算成小数约为 0.9921733。只想知道每个细胞的群号，可以直接从分群表里取，不用再跑一次 Louvain。

The fifth item, `settings`, records how the search ran. Check the graph, neighbor count and algorithm before comparing runs.

`fit` 的第五项 `settings` 记录了这次用的参数。比较两次结果之前，可以先核对一下图名、近邻数和算法。

```r
# fit$settings is a list. Select three settings by name.
# fit$settings 是参数列表。这里按名称查看三项设置。
fit$settings[c("graph", "k_used", "louvain_engine")]
```

```text
$graph
[1] "RNA_snn"

$k_used
[1] 30

$louvain_engine
[1] "simple"
```

## 4. Save the labels · 把分群写回 Seurat

`id` holds the text `"P6"`. The double brackets in `fit$partitions[[id]]` retrieve that column. Use cell names to put the labels in Seurat's cell order, even if the table has been sorted. Choose a new column name if `mml_group` already exists.

`id` 里存的是字符串 `"P6"`，所以 `fit$partitions[[id]]` 取出的就是 P6 这一列。即使你给表格重新排过序，只要按细胞名逐一匹配，群号就能填到对应的细胞上。如果 Seurat 对象里已经有 `mml_group` 这一列，记得给新列换个名字。

```r
# id is the name of a partition column, here the string "P6".
# id 是分群表中的列名，这里是字符串 "P6"。
id <- rec$representative_partition
# labels is an integer vector named by cell ID.
# labels 是整数向量，每个群号都带有对应的细胞名。
labels <- setNames(fit$partitions[[id]], fit$partitions$cell)
# Check that each cell has a unique match before saving.
# 保存前检查每个细胞名能否唯一匹配。
stopifnot(!anyDuplicated(names(labels)), all(colnames(clustered) %in% names(labels)))
# Save one cluster label per cell in a new metadata column.
# 按细胞名找到对应的群号，存入新列 mml_group。
clustered$mml_group <- labels[colnames(clustered)]
table(clustered$mml_group, useNA = "ifany")
```

```text
 1  2  3
36 19 25
```

The three groups account for all 80 cells. `clustered$mml_group` is a new metadata column. The active Seurat identities stay unchanged. If the graph covers only some cells, the membership table still contains a row for every cell in the object. Cells outside the graph have `NA` labels.

三群分别有 36、19 和 25 个细胞，加起来正好是 80 个。群号保存在新增的 `clustered$mml_group` 列里，Seurat 当前使用的分群标签没有改变。如果 SNN 图只包含部分细胞，分群表仍会列出对象里的所有细胞，图里没有的细胞，群号一栏会显示 `NA`。

## 5. Reduce the search · 缩短运行时间

```r
# small is a Seurat object holding the limited search results.
# small 是 Seurat 对象，保存了设定上限后的搜索结果。
small <- EnumerateLouvain(
  pbmc, graph = "RNA_snn", k = 30, weights = "jaccard",
  r_max = 1, max_clusters = 3, workers = 2
)
nrow(MMLResults(small)$scores)
```

```text
[1] 6
```

This search uses up to two workers and keeps six clusterings. `r_max = 1` covers resolutions from 0 through 1. `max_clusters = 3` retains solutions with one, two or three groups. Simple can skip work when it can prove that no eligible solution remains. Increase the limits when you want to look beyond that range.

这次最多用两个线程，找到了六种方案。`r_max = 1` 把分辨率限制在 0 到 1 之间，包含两个端点。`max_clusters = 3` 表示只保留分成一群、两群或三群的方案。只要能确定余下的方案都会超过群数上限，Simple 就能跳过这部分计算。想看更多方案时，可以调高相应的上限。

## 6. Match Seurat Louvain or Leiden · 使用 Seurat 的 Louvain 或 Leiden

Start with the same 80 cells. Set `louvain_engine = "seurat"` and choose the algorithm you would use in Seurat 5.5. **You do not need to pick a resolution.** Both examples search all nonnegative resolutions. With 80 cells, every solution fits within the default cap of 101 clusters.

还是用这 80 个细胞。把 `louvain_engine` 设为 `"seurat"`，再按 Seurat 5.5 的编号选择算法即可。**分辨率不用事先选。** 下面两个例子都会搜索所有非负分辨率。80 个细胞最多分成 80 群，所以默认的 101 群上限不会排除任何方案。

### Louvain

Use algorithm 1 for Louvain or 2 for Louvain with multilevel refinement. Count the rows of `scores`, then use `is_max` to display all solutions with the highest classical modularity.

选 1 就是 Louvain，选 2 则会在多个层次上进一步细化分群。先看 `scores` 有多少行，就知道找到了多少种方案。再用 `is_max` 筛出经典模块度最高的方案。

```r
# lou_obj is a Seurat object with the Louvain results.
# lou_obj 是存有 Louvain 结果的 Seurat 对象。
lou_obj <- EnumerateLouvain(
  object = pbmc, graph = "RNA_snn", k = 30,
  louvain_engine = "seurat",
  seurat.control = list(algorithm = 1)
)
# lou is a list. Each row in lou$scores describes one clustering.
# lou 是 Louvain 的结果列表，评分表 lou$scores 中每行对应一种方案。
lou <- MMLResults(lou_obj)
nrow(lou$scores)
subset(lou$scores, is_max, select = c(partition, n_clusters, modularity))
```

```text
[1] 73
  partition n_clusters modularity
3        P3          3  0.1433019
```

Of the 73 clusterings, P3 has the highest modularity and gives three clusters. Use `head(lou$partitions["P3"])` to see the first few cells and `lou$intervals` to see the resolution ranges. Match the seed, starts and iteration limit when comparing with `FindClusters()`. If you only need final labels, adding `keep.raw = FALSE` to `seurat.control` allows earlier filtering by final cluster count.

这 73 种方案中，P3 的模块度最高，把 80 个细胞分成了三群。用 `head(lou$partitions["P3"])` 看前几个细胞的群号，用 `lou$intervals` 查各方案对应的分辨率。想和 `FindClusters()` 的结果比较，记得把随机种子、启动次数和迭代上限设成一样的值。如果只需要最终的群号，可以在 `seurat.control` 里加上 `keep.raw = FALSE`，这样就能更早按最终群数筛选方案。

### Leiden

Change the algorithm number to 4. 把算法编号换成 4。

```r
# lei_obj is a Seurat object with the Leiden results.
# lei_obj 是存有 Leiden 结果的 Seurat 对象。
lei_obj <- EnumerateLouvain(
  object = pbmc, graph = "RNA_snn", k = 30,
  louvain_engine = "seurat",
  seurat.control = list(algorithm = 4)
)
# lei is a list. Use lei$scores to compare Leiden clusterings.
# lei 是 Leiden 的结果列表，各方案的得分都在 lei$scores 里。
lei <- MMLResults(lei_obj)
nrow(lei$scores)
subset(lei$scores, is_max, select = c(partition, n_clusters, modularity))
```

```text
[1] 373
    partition n_clusters modularity
365      P365          2  0.1344452
```

Of the 373 clusterings, P365 has the highest modularity and gives two clusters. Use `head(lei$partitions["P365"])` to inspect the labels. Each run assigns its own partition IDs. Compare cell memberships across runs.

这次找到了 373 种方案，模块度最高的 P365 把细胞分成了两群。用 `head(lei$partitions["P365"])` 可以看到前几个细胞的群号。每次运行都会重新给方案编号。想比较两次结果，要看具体哪些细胞分在了一起。

Algorithm 4 follows Seurat 5.5's `leidenbase` modularity route (RBConfiguration). Each positive matrix entry becomes a directed unit edge. Classical modularity is scored on the weighted graph without self-loops. The igraph backend and CPM are outside this model. Near a tie, MML's exact arithmetic can give a different answer from Seurat's floating-point calculations.

算法 4 对应 Seurat 5.5 通过 `leidenbase` 运行的 Leiden 算法，优化目标是 RBConfiguration。优化时，矩阵里每个大于零的值都对应一条权重为 1 的有向边。计算经典模块度时，MML 则使用去掉自环的加权图。这个模式不支持 igraph 后端或 CPM 目标。MML 用精确算术，Seurat 用浮点数计算。两个候选群的得分很接近时，两者可能选出不同的群。

<details>
<summary>Optional · Compare a previous resolution · 以前用的分辨率对应哪种方案？</summary>

If you previously used 0.8, run `lou$queries`. By default MML includes a lookup at 0.8 (4/5). Here it returns P2, while the highest modularity occurs at P3. Run `head(lou$query_idents)` for the labels at the queried resolution.

假如你之前在 Seurat 里把分辨率设为 0.8，想知道这次哪个方案跟它对应，可以直接看 `lou$queries`。MML 默认会查一次 0.8（即 4/5）。在这个例子里，0.8 对应 P2，模块度最高的却是 P3。用 `head(lou$query_idents)` 还能查到分辨率为 0.8 时前几个细胞的群号。

To look up several values, add `resolution = c(0.5, 0.8)` to `seurat.control`. Set `resolution = NULL` to skip the lookup. Neither option changes the enumerated solutions. Use `r_max` to set a search limit.

要同时查几个分辨率，可以在 `seurat.control` 里加上 `resolution = c(0.5, 0.8)`。不需要查询时就设为 `resolution = NULL`。这两种写法都不影响 MML 能找到哪些方案。要限制搜索范围，用的是 `r_max`。

</details>

## 7. Use your own data · 换成自己的数据

If you start with raw counts, follow [Seurat’s guided clustering tutorial](https://satijalab.org/seurat/articles/pbmc3k_tutorial) through the principal component analysis (PCA) step. For the next two examples, install Seurat once with `install.packages("Seurat")` if needed.

如果只有原始计数矩阵，可以先跟着 [Seurat 聚类教程](https://satijalab.org/seurat/articles/pbmc3k_tutorial)做完预处理和主成分分析（PCA）。接下来的两个例子都要用完整的 Seurat 包。还没装的话，先运行一次 `install.packages("Seurat")`。

If you already ran `FindNeighbors()`, use `SeuratObject::Graphs(pbmc)` to check the SNN name. In step 2, replace `pbmc`, `graph` and `k` with your object, graph name and original `k.param`. If you have an RNA object with PCA results but no SNN graph, the example below builds one using the full **Seurat** package. Replace `pbmc` with your object and select the appropriate principal components.

已经跑过 `FindNeighbors()` 的话，用 `SeuratObject::Graphs(pbmc)` 查一下 SNN 图名，就可以回到第 2 步，把 `pbmc` 换成自己的对象，`graph` 填图名，`k` 填建图时用的 `k.param`。如果 RNA 对象里已经有 PCA 结果，但还没建 SNN 图，就用下面的 **Seurat** 代码建图。记得换掉示例里的 `pbmc`，并根据自己的数据选择主成分。

```r
library(Seurat)
# mine is a Seurat object with a newly built SNN graph.
# mine 是包含新建 SNN 图的 Seurat 对象。
mine <- FindNeighbors(pbmc, reduction = "pca", dims = 1:10, k.param = 20)
Graphs(mine)
# mine_out is the Seurat object after the search on this graph.
# mine_out 是本次搜索返回的 Seurat 对象。
mine_out <- EnumerateLouvain(
  mine, graph = "RNA_snn", k = 20, weights = "jaccard",
  r_max = 1, max_clusters = 10
)
# mine_fit is the result list for the new graph.
# mine_fit 是对新图分群后得到的结果列表。
mine_fit <- MMLResults(mine_out)
head(mine_fit$scores[c("partition", "n_clusters", "modularity")])
```

Here `dims = 1:10` uses the first ten principal components. `k.param = 20` builds neighborhoods of 20 cells, so the MML call uses `k = 20`. Pick the graph ending in `_snn`. With other graph weights, the default `weights = "auto"` may approximate them. If you rerun the example with `weights = "auto"`, check `mine_fit$settings$auto_weights` for the size of the change. To preserve stored weights exactly, omit `k` and set `weights = "stored"`.

`dims = 1:10` 表示用前十个主成分建图。这里每个细胞取 20 个近邻（`k.param = 20`），所以调用 MML 时也要填 `k = 20`。在 `Graphs(mine)` 列出的图名中，选以 `_snn` 结尾的那个。如果图的权重采用其他算法计算，默认的 `weights = "auto"` 可能会用近似值。把上例改成 `weights = "auto"` 再运行一次，可以在 `mine_fit$settings$auto_weights` 里查看误差。想原样保留图中存储的权重，就省略 `k`，把 `weights` 设为 `"stored"`。

<details>
<summary>Recreate the Python ten-cell example in Seurat · 用 Seurat 复现 Python 教程中 10 个细胞的例子</summary>

These two simulated genes vary in opposite directions. `t(counts)` puts the cells in rows for `FindNeighbors()`. This tiny example illustrates graph construction. For real RNA data, use the processed object and dimensions appropriate to your analysis.

这里模拟了两个基因。一个基因的表达量逐渐升高，另一个逐渐降低。用 `t(counts)` 转置计数矩阵，每行就对应一个细胞，可以传给 `FindNeighbors()` 建图。这个小例子用于演示建图过程。分析真实数据时，记得先按自己的流程做预处理和降维。

```r
library(Seurat)
# counts is a matrix with two gene rows and ten cell columns.
# counts 是模拟的计数矩阵，两行对应两个基因，十列对应十个细胞。
counts <- rbind(geneA = 1:10, geneB = 10:1)
colnames(counts) <- paste0("cell", 1:10)
# toy is a Seurat object built from the simulated counts.
# toy 是用模拟计数创建的 Seurat 对象。
toy <- CreateSeuratObject(Matrix::Matrix(counts, sparse = TRUE))
# g is a list of graphs. g$snn is the shared nearest neighbor graph.
# g 是存放图的列表，其中 g$snn 是共享近邻图。
g <- FindNeighbors(t(counts), k.param = 3, nn.method = "rann", verbose = FALSE)
toy[["RNA_snn"]] <- g$snn
# toy_out is the Seurat object with the ten-cell results.
# toy_out 是 Seurat 对象，里面保存了这 10 个细胞的分群结果。
toy_out <- EnumerateLouvain(
  toy, graph = "RNA_snn", k = 3, weights = "jaccard",
  r_max = Inf, max_clusters = Inf
)
# toy_fit is the result list for the ten simulated cells.
# toy_fit 是这 10 个模拟细胞的结果列表。
toy_fit <- MMLResults(toy_out)
subset(toy_fit$intervals, partition == "P8")
```

```text
  partition lower upper lower_closed upper_closed n_clusters
8        P8 45/17 45/17         TRUE         TRUE          5
```

Both endpoints are the same and both are included. This grouping occurs only at 45/17. 这个区间的左右端点相同，且都包含在区间内，所以只有分辨率恰好等于 45/17 时才会得到 P8。

</details>

See `?EnumerateLouvain` for all arguments and `?MMLResume` for resuming long Simple runs. 想查全部参数，运行 `?EnumerateLouvain`。想从上次保存的位置继续运行 Simple Louvain，可以看 `?MMLResume`。

[Junbo Wang · 王俊博](mailto:1124315977@qq.com) · [Guobin Li · 李国斌](mailto:434471183@qq.com) · [Jianyou Liao · 廖建友](mailto:liaojy3@mail.sysu.edu.cn) · [GPL-3](inst/COPYING)

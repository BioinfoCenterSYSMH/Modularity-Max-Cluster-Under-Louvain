# MML for R

[Installation and examples](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain#r) · [中文安装与示例](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/blob/main/README.zh-CN.md#r) · [Package downloads](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/latest)

**Extra practice with 80 cells.** Once MML is installed, you can run steps 1–6 without downloading any data. For the example with a UMAP plot, start with the [498-cell walkthrough](../docs/examples/r.md).

**80 个细胞的补充练习。** 安装 MML 后，无需另外下载数据即可运行第 1–6 步。想先看 UMAP 上的分群结果，请从[498 细胞绘图示例](../docs/examples/r.zh-CN.md)开始。

**Which cells belong together?** Start with 80 blood cells, find the different ways Louvain can group them, then save one grouping in Seurat. Run the R blocks in order after installing MML. The example data come with `SeuratObject`, a dependency of MML.

**哪些细胞分在一起？** 从 80 个血细胞出发，找出 Louvain 能给出的不同分群，再把选中的方案保存到 Seurat 对象里。安装 MML 后按顺序运行下面的 R 代码即可。示例数据来自安装 MML 时一并安装的 `SeuratObject` 包。

## 1. Inspect the input · 看看输入是什么

```r
library(MML)
# pbmc is a Seurat object with 80 cells and their SNN graph.
# pbmc 是一个 Seurat 对象，包含 80 个细胞和它们的 SNN 图。
pbmc <- SeuratObject::pbmc_small
# Graphs() lists graph names. [[ ]] retrieves one graph by name.
# Graphs() 列出图名，双中括号 [[ ]] 按名称取出其中一张图。
SeuratObject::Graphs(pbmc)
dim(pbmc[["RNA_snn"]])
```

```text
[1] "RNA_snn"
[1] 80 80
```

`<-` saves a value under a name. Here `pbmc` is a Seurat object. `Graphs(pbmc)` lists its graphs. The shared nearest neighbor (SNN) graph `RNA_snn` has one row and one column per cell. Each entry tells us how much the neighborhoods of two cells overlap. MML needs this graph inside a Seurat object. A matrix of gene counts alone cannot tell it which graph to use.

`<-` 把结果保存到左边的名字里。这里的 `pbmc` 是一个 Seurat 对象。`Graphs(pbmc)` 列出对象里的图。`RNA_snn` 是一张共享近邻图，行和列都代表细胞，所以是 80 行、80 列。每个数值反映两个细胞的近邻有多少重叠。MML 需要一个带图的 Seurat 对象，不能直接传入基因表达计数矩阵。

This example records the original neighbor count in its command history. The name `BuildSNN.RNA.pca` is specific to this dataset.

这个示例在操作记录中保存了建图时的近邻数。下面的记录名 `BuildSNN.RNA.pca` 是这份数据特有的。

```r
SeuratObject::Command(pbmc, "BuildSNN.RNA.pca", value = "k.param")
```

```text
[1] 30
```

## 2. Run the search · 运行核心函数

```r
# clustered is a Seurat object with the MML results attached.
# clustered 仍是 Seurat 对象，里面多了 MML 的计算结果。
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
| `object` | The Seurat object containing the graph. 存有图的 Seurat 对象。 |
| `graph` | The name returned by `Graphs()`. 选择对象中哪一张图。 |
| `k` | Number of neighbors used to build the graph. 建图时每个细胞的近邻数，和最终分几群是两回事。 |
| `weights = "jaccard"` | Check that the weights match the stated neighbor count. 严格核对图上的 Jaccard 权重与近邻数是否相符。 |
| `r_max = Inf` | Search all nonnegative resolutions. 从 0 开始，不设分辨率上限。 |
| `max_clusters = Inf` | Keep every cluster count. The default cap is 101. 保留所有群数。省略时默认最多保留 101 群。 |

`EnumerateLouvain()` uses Simple Louvain by default. It returns a Seurat object with the results attached. Read them from **`clustered`**, the returned object. The original `pbmc` is still available for other runs.

`EnumerateLouvain()` 默认运行 Simple Louvain，返回一个带有计算结果的 Seurat 对象。请从返回的 **`clustered`** 中读取结果。原来的 `pbmc` 还可以用来尝试其他设置。

```r
# fit is a list of four result tables and the settings for this run.
# fit 是一个列表，包含四张结果表和本次运行的设置。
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

我们把结果列表取名为 `fit`。里面有四张表和一份运行设置。用 `$` 可以取出其中一项。例如，`fit$scores` 是评分表，`head()` 默认让你先看前六行。

## 3. Read the results · 读懂结果

### Which grouping scores highest? · 哪个方案得分最高？

```r
# fit$scores is a data frame with one row per clustering.
# fit$scores 是评分表（data.frame），每行是一套分群方案。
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

每行是一套分群方案。`P6` 是**第六套方案**，其中有**三群**。`is_max` 为 `TRUE` 表示该方案的经典模块度最高。下面用 `subset()` 从全部 111 行中选出最高分方案，并列第一的也会保留。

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
# fit$partitions 是细胞分群表（data.frame），每行一个细胞。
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

`partitions` 每行代表一个细胞。最左侧是 R 显示的行名，和 `cell` 列相同。前三个细胞在两个方案里都分在一起。再看第二张表的第一行。P5 的第一群有 41 个细胞，到了 P6，其中 36 个仍在一起，另 5 个和原第二群中的 14 个细胞组成一群。不同方案中的群编号各自独立。

### Which resolutions produce P6? · 什么分辨率会得到 P6？

`intervals` gives the lower and upper endpoints of each range as exact fractions. The same clustering can occur in several ranges, so the 111 clusterings cover 117 intervals. The block below converts the long fractions into rounded numbers for display. The original values in `fit` stay exact.

`intervals` 用精确分数记录每段分辨率的左右端点。同一套分群可能出现在多段区间中，所以 111 种方案对应 117 段区间。下面把长分数转成便于阅读的小数，`fit` 中的原值保持不变。

```r
# decimal() converts fraction strings to numbers for display.
# decimal 是一个辅助函数，把分数字符串转为便于阅读的数值。
decimal <- function(x) {
  vapply(strsplit(x, "/", fixed = TRUE), function(parts) {
    if (length(parts) == 1) return(as.numeric(parts[1]))
    as.numeric(parts[1]) / as.numeric(parts[2])
  }, numeric(1))
}

# ranges copies the fit$intervals data frame, one row per range.
# ranges 是区间表 fit$intervals 的副本（data.frame），每行一段分辨率区间。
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

`TRUE` 表示包含这一端点。P6 的分辨率大约在 0.94283 和 1.04152 之间，**两个端点都不包含**。例如，分辨率 1 落在区间内。判断边界归属时请使用 `fit$intervals` 中的精确分数。

### Why does the recommendation show NA? · 为什么推荐值是 NA？

```r
# rec is the one-row fit$recommendation data frame.
# rec 是推荐表 fit$recommendation（data.frame），只有一行。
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

P6 不包含左端点。在区间内任选一个分辨率，总能找到一个略小的值，仍然得到 P6。因此最低可取值不存在，`recommended_resolution` 显示 `NA`。`rec$representative_resolution` 给出了区间内一个确实可用的精确分数。若只需要细胞标签，可以直接取用，省去重新聚类的步骤。

The fifth item, `settings`, records how the search ran. Check the graph, neighbor count and algorithm before comparing runs.

第五项 `settings` 记录这次运行的参数。比较两次结果前，可以先核对图名、近邻数和算法。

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

`id` 保存的是字符串 `"P6"`。`fit$partitions[[id]]` 取出同名的那一列。下面按细胞名对齐标签，即使前面重新排列过表格，也能把标签写给对应的细胞。如果对象里已经有 `mml_group` 列，请另取一个新列名。

```r
# id is the name of a partition column, here the string "P6".
# id 是方案列名，这里是字符串 "P6"。
id <- rec$representative_partition
# labels is an integer vector named by cell ID.
# labels 是整数向量，每个群号都带有对应的细胞名。
labels <- setNames(fit$partitions[[id]], fit$partitions$cell)
# Check that each cell has a unique match before saving.
# 保存前检查每个细胞名能否唯一匹配。
stopifnot(!anyDuplicated(names(labels)), all(colnames(clustered) %in% names(labels)))
# Save one cluster label per cell in a new metadata column.
# 按细胞名对齐群号，写入新列 mml_group。
clustered$mml_group <- labels[colnames(clustered)]
table(clustered$mml_group, useNA = "ifany")
```

```text
 1  2  3
36 19 25
```

The three groups account for all 80 cells. `clustered$mml_group` is a new metadata column. The active Seurat identities stay unchanged. If the graph covers only some cells, the membership table still contains a row for every cell in the object. Cells outside the graph have `NA` labels.

三群共 80 个细胞。`clustered$mml_group` 是新增的细胞信息列，原来激活的 Seurat 分群保持不变。若图里只包含部分细胞，分群表仍保留对象中的全部细胞，图外细胞的群号显示为 `NA`。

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

这次最多用两个线程，得到六套方案。`r_max = 1` 搜索从 0 到 1 的所有分辨率，含 1。`max_clusters = 3` 保留一群、两群或三群的方案。Simple 引擎在能够确定后续方案一定超限时可以提前停止。若想查看范围外的方案，请调高相应上限。

## 6. Match Seurat Louvain or Leiden · 使用 Seurat 的 Louvain 或 Leiden

Start with the same 80 cells. Set `louvain_engine = "seurat"` and choose the algorithm you would use in Seurat 5.5. **You do not need to pick a resolution.** Both examples search all nonnegative resolutions. With 80 cells, every solution fits within the default cap of 101 clusters.

继续用刚才的 80 个细胞。把 `louvain_engine` 设为 `"seurat"`，再按 Seurat 5.5 的编号选择算法。**无需预先选择分辨率。** 下面两个例子都覆盖所有非负分辨率。因为只有 80 个细胞，默认的 101 群上限能容纳全部方案。

### Louvain

Use algorithm 1 for Louvain or 2 for Louvain with multilevel refinement. Count the rows of `scores`, then use `is_max` to display all solutions with the highest classical modularity.

算法 1 是 Louvain，算法 2 增加多层细化。先统计 `scores` 的行数，再用 `is_max` 筛出所有经典模块度最高的方案。

```r
# lou_obj is a Seurat object with the Louvain results.
# lou_obj 是存有 Louvain 结果的 Seurat 对象。
lou_obj <- EnumerateLouvain(
  object = pbmc, graph = "RNA_snn", k = 30,
  louvain_engine = "seurat",
  seurat.control = list(algorithm = 1)
)
# lou is a list. Each row in lou$scores describes one clustering.
# lou 是 Louvain 结果列表。评分表 lou$scores 每行代表一套方案。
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

73 种方案中，P3 的模块度最高，分为三群。用 `head(lou$partitions["P3"])` 可以查看前几个细胞的群号，用 `lou$intervals` 查看各方案覆盖的分辨率区间。与 `FindClusters()` 比较时，请对齐种子、启动次数和迭代上限。若只需要最终标签，可在 `seurat.control` 内加入 `keep.raw = FALSE`，让算法更早按最终群数筛选。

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
# lei 是 Leiden 结果列表。用评分表 lei$scores 比较各套方案。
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

373 种方案中，P365 的模块度最高，分为两群。可以用 `head(lei$partitions["P365"])` 查看群号。不同运行中的方案分别编号，比较时请看细胞归属。

Algorithm 4 follows Seurat 5.5's `leidenbase` modularity route (RBConfiguration). Each positive matrix entry becomes a directed unit edge. Classical modularity is scored on the weighted graph without self-loops. The igraph backend and CPM are outside this model. Near a tie, MML's exact arithmetic can give a different answer from Seurat's floating-point calculations.

算法 4 对应 Seurat 5.5 的 `leidenbase` 模块度路径（RBConfiguration）。优化时，每个正值矩阵项对应一条有向单位边。另在去掉自环的加权图上计算经典模块度。此模式不支持 igraph 后端或 CPM 目标。接近平局时，MML 的精确算术可能与 Seurat 的浮点计算给出不同结果。

<details>
<summary>Optional · Compare a previous resolution · 进阶选读，查看以前用的分辨率对应哪个方案</summary>

If you previously used 0.8, run `lou$queries`. By default MML includes a lookup at 0.8 (4/5). Here it returns P2, while the highest modularity occurs at P3. Run `head(lou$query_idents)` for the labels at the queried resolution.

假如你以前用的是 0.8，运行 `lou$queries` 可以查看 MML 默认附带的查询结果。本例中，0.8（即 4/5）对应 P2，而模块度最高的是 P3。运行 `head(lou$query_idents)` 可查看查询位置上前几个细胞的群号。

To look up several values, add `resolution = c(0.5, 0.8)` to `seurat.control`. Set `resolution = NULL` to skip the lookup. Neither option changes the enumerated solutions. Use `r_max` to set a search limit.

若想同时查询多个位置，可以在 `seurat.control` 中加入 `resolution = c(0.5, 0.8)`。用 `resolution = NULL` 可以关闭附加查询。两种设置都不会改变枚举结果。要限制搜索范围，请设置 `r_max`。

</details>

## 7. Use your own data · 换成自己的数据

If you start with raw counts, follow [Seurat’s guided clustering tutorial](https://satijalab.org/seurat/articles/pbmc3k_tutorial) through the principal component analysis (PCA) step. For the next two examples, install Seurat once with `install.packages("Seurat")` if needed.

如果手里只有原始计数，先按 [Seurat 聚类教程](https://satijalab.org/seurat/articles/pbmc3k_tutorial)完成预处理和主成分分析（PCA）。接下来两个例子要用完整的 Seurat 包。如果尚未安装，请先运行一次 `install.packages("Seurat")`。

If you already ran `FindNeighbors()`, use `SeuratObject::Graphs(pbmc)` to check the SNN name. In step 2, replace `pbmc`, `graph` and `k` with your object, graph name and original `k.param`. If you have an RNA object with PCA results but no SNN graph, the example below builds one using the full **Seurat** package. Replace `pbmc` with your object and select the appropriate principal components.

如果已经运行过 `FindNeighbors()`，用 `SeuratObject::Graphs(pbmc)` 查看 SNN 图名。回到第 2 步，换上你的对象、图名和建图时的 `k.param`。如果 RNA 对象已有主成分分析（PCA）结果但还没有 SNN 图，可用完整的 **Seurat** 包按下面的方式建图。把 `pbmc` 换成你的对象，并根据实际数据选择主成分。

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
# mine_fit 是新图对应的结果列表。
mine_fit <- MMLResults(mine_out)
head(mine_fit$scores[c("partition", "n_clusters", "modularity")])
```

Here `dims = 1:10` uses the first ten principal components. `k.param = 20` builds neighborhoods of 20 cells, so the MML call uses `k = 20`. Pick the graph ending in `_snn`. With other graph weights, the default `weights = "auto"` may approximate them. If you rerun the example with `weights = "auto"`, check `mine_fit$settings$auto_weights` for the size of the change. To preserve stored weights exactly, omit `k` and set `weights = "stored"`.

这里 `dims = 1:10` 选取前十个主成分。`k.param = 20` 表示建图时用 20 个近邻，所以调用 MML 时填 `k = 20`。请选用名称以 `_snn` 结尾的图。对于其他权重，默认的 `weights = "auto"` 可能做近似处理，用 `weights = "auto"` 重新运行这个例子后，可查看 `mine_fit$settings$auto_weights` 了解误差。若要精确保留存储的权重，省略 `k`，设置 `weights = "stored"`。

<details>
<summary>Recreate the Python ten-cell example in Seurat · 用 Seurat 复现 Python 的 10 细胞示例</summary>

These two simulated genes vary in opposite directions. `t(counts)` puts the cells in rows for `FindNeighbors()`. This tiny example illustrates graph construction. For real RNA data, use the processed object and dimensions appropriate to your analysis.

模拟两个变化方向相反的基因。`t(counts)` 把细胞放在行上，供 `FindNeighbors()` 建图。这个小例子用来演示建图过程。对于真实数据，请按自己的分析流程先做预处理与降维。

```r
library(Seurat)
# counts is a matrix with two gene rows and ten cell columns.
# counts 是模拟计数矩阵，2 行代表基因，10 列代表细胞。
counts <- rbind(geneA = 1:10, geneB = 10:1)
colnames(counts) <- paste0("cell", 1:10)
# toy is a Seurat object built from the simulated counts.
# toy 是用模拟计数创建的 Seurat 对象。
toy <- CreateSeuratObject(Matrix::Matrix(counts, sparse = TRUE))
# g is a list of graphs. g$snn is the shared nearest neighbor graph.
# g 是图的列表，其中 g$snn 是共享近邻图。
g <- FindNeighbors(t(counts), k.param = 3, nn.method = "rann", verbose = FALSE)
toy[["RNA_snn"]] <- g$snn
# toy_out is the Seurat object with the ten-cell results.
# toy_out 是存有十细胞示例结果的 Seurat 对象。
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

Both endpoints are the same and both are included. This grouping occurs only at 45/17. 左右端点相同，且都包含在内，因此这套方案只在 45/17 出现。

</details>

See `?EnumerateLouvain` for all arguments and `?MMLResume` for resuming long Simple runs. 参数详见 `?EnumerateLouvain`，Simple 断点接续详见 `?MMLResume`。

[Junbo Wang · 王俊博](mailto:1124315977@qq.com) · [Guobin Li · 李国斌](mailto:434471183@qq.com) · [Jianyou Liao · 廖建友](mailto:liaojy3@mail.sysu.edu.cn) · [GPL-3](inst/COPYING)

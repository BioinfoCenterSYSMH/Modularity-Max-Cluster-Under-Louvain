# 用 R 和 Seurat 给 498 个细胞分群

[English](r.md) · [MML 首页](../../README.zh-CN.md) · [同一示例的 Python 版](python.zh-CN.md) · [完整脚本](first-run.R)

把这 498 个细胞分成 8 群或 9 群，差别在哪里？你会从一张已建好的共享近邻图（SNN）出发，用 MML 列出分群方案，按模块度选出一套，再画图比较。

[看图](#plot) · [用几何指标挑选](#geometry) · [缩短计算时间](#limits) · [Seurat Louvain 和 Leiden](#seurat) · [换成自己的数据](#own)

## 先安装 MML 和所需的 R 包

下面两种方式**选一种**，点击展开，把代码复制到 RStudio 或 R 的控制台运行。安装好 MML 0.3.1.9080 后，在同一个窗口按顺序运行示例。每一步先给代码，再展示运行结果，只需复制代码。输出开头的 `[1]` 是 R 打印时用的位置标记。

<details>
<summary>Windows x64，R 4.6.x · 安装免编译包</summary>

```r
install.packages(c("digest", "filelock", "Matrix", "parallelly",
                   "Rcpp", "SeuratObject", "withr"))
# url 是字符串，保存安装包所在的下载地址。
url <- "https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/download/v0.3.1.9080"
install.packages(paste0(url, "/MML_0.3.1.9080.zip"),
                 repos = NULL, type = "win.binary")
```

</details>

<details>
<summary>macOS、Linux 或已配置编译器的 Windows · 从源码安装</summary>

需要 R 4.2 或更新版本。macOS 请先安装 Xcode 命令行工具，Linux 需要支持 C++17 的编译器，Windows 需要与 R 版本匹配的 Rtools。

```r
install.packages("remotes")
remotes::install_github(
  "BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain",
  ref = "v0.3.1.9080", subdir = "MML", upgrade = "never"
)
```

</details>

再安装画图和几何评分要用的包，已安装的可以跳过。

```r
install.packages(c("Seurat", "clusterCrit", "cluster"))
```

## 1. 读入示例，看看图在哪里

[教学文件](../hesc/README.md)已经准备好分群用的图、评分用的 10 个主成分以及画图用的 UMAP 坐标。R 里的 `<-` 把右边的结果存到左边的变量中。`readRDS()` 打开下载好的文件。下面的代码会先核对[文件版本和校验值](../hesc/README.md#checksums)。

```r
library(Seurat)
library(MML)

# url 和 path 是字符串，分别保存下载地址和临时文件名。
url <- "https://raw.githubusercontent.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/9b553c25c2057c2d5b9ffee9b991c1ead2575253/docs/hesc/hesc.rds"
path <- tempfile(fileext = ".rds")
download.file(url, path, mode = "wb", quiet = TRUE)
# expected 是这份教学文件的 SHA-256 校验值（字符串），读入前先核对。
expected <- "f91ce558b11f5e15e03001556028b973bbb7ed6f95dfafbe7512c375db82a78c"
if (digest::digest(file = path, algo = "sha256") != expected) {
  stop("The file does not match the tutorial. Download it again.")
}

# hesc 是 Seurat 对象，里面有细胞、邻接图和坐标。
hesc <- readRDS(path)
print(Graphs(hesc))
print(dim(hesc[["RNA_snn"]]))
```

```text
[1] "RNA_snn"
[1] 498 498
```

图名是 `RNA_snn`。它的 498 行和 498 列对应同一批细胞。每个数值反映两个细胞通过共同近邻联系得有多紧密。

## 2. 用 `EnumerateLouvain()` 列出分群方案

把 Seurat 对象 `hesc` 和图名交给 MML。建这张图时，每个细胞取了 `k = 20` 个近邻。`weights = "jaccard"` 会按这个近邻数核对边的权重。把两个上限都设为无穷大，就能用 Simple Louvain 搜索所有非负分辨率，保留所有群数。

```r
# clustered 是保存了 MML 结果的 Seurat 对象。
clustered <- EnumerateLouvain(
  object = hesc, graph = "RNA_snn", k = 20,
  weights = "jaccard", r_max = Inf, max_clusters = Inf
)

# fit 是列表，里面有四个数据框和一个记录参数的列表。
fit <- MMLResults(clustered)
print(names(fit))
# scores 数据框每行是一种方案，intervals 数据框每行是一段分辨率区间。
print(nrow(fit$scores))
print(nrow(fit$intervals))
```

```text
[1] "partitions"     "intervals"      "scores"         "recommendation"
[5] "settings"
[1] 975
[1] 992
```

`EnumerateLouvain()` 返回 Seurat 对象。用 `MMLResults()` 从中取出结果，保存为**列表** `fit`。`$` 用来打开列表中的一项。这里共得到 **975 种分群方案和 992 个区间**。同一种方案可以出现在多个区间里。

| 取出哪一项 | 类型 | 可以看什么 |
| --- | --- | --- |
| `fit$scores` | 数据框 | 每种方案一行，查看群数和得分 |
| `fit$partitions` | 数据框 | 每个细胞一行，每种方案一列群号 |
| `fit$intervals` | 数据框 | 哪些分辨率会得到这个方案 |
| `fit$recommendation` | 数据框 | 一个最高分方案及能得到它的分辨率 |
| `fit$settings` | 列表 | 图名、近邻数等运行参数 |

## 3. 从评分表里挑一个方案

用 `head()` 看前六行。`partition` 是方案编号，`n_clusters` 才是这个方案分成了几群。

```r
# scores 是从 fit$scores 取出四列组成的数据框。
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

**P6 是第六种方案，把细胞分成了八群。** 末列的 `TRUE` 表示它的经典模块度在 975 种方案中最高。换成自己的数据时，最高分可能排在后面。用 `subset(scores, is_max)` 能看到所有最高分方案，包括并列的情况。

```r
# chosen 是字符串，保存选中的方案编号。
chosen <- "P6"
# fit$partitions 是数据框。每行是一个细胞，每个以 P 开头的列是一种方案。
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

左边是细胞名，右边是 P6 里的群号。前两个细胞分别属于第 1 群和第 2 群。现在就能用这些群号画图。要查看 P6 对应的精确分辨率区间，可以运行 `subset(fit$intervals, partition == chosen)`。

<a id="plot"></a>

## 4. 用 `DimPlot()` 画出选中的分群

按 `chosen` 取出那一列群号。用细胞名匹配，即使行的顺序变了，群号也能写回对应的细胞。新列取名 `mml_group`。下面的输出依次给出第 1 到第 8 群的细胞数。

```r
# labels 是带细胞名的整数向量，每个细胞对应一个群号。
labels <- setNames(fit$partitions[[chosen]], fit$partitions$cell)
# mml_group 是因子。按细胞名对齐后，把群号当作类别。
clustered$mml_group <- factor(labels[colnames(clustered)])
print(table(clustered$mml_group))

# colors 是字符向量，给示例中第 1 到第 9 群依次配色。
colors <- c("#33A02C", "#6A3D9A", "#A6CEE3", "#E31A1C", "#B2DF8A",
          "#FB9A99", "#1F78B4", "#B15928", "#FF7F00")
if (nlevels(clustered$mml_group) > length(colors)) colors <- NULL
# p 是 patchwork 绘图对象，用 print() 显示。
p <- DimPlot(clustered, reduction = "umap", group.by = "mml_group",
             cols = colors, pt.size = 0.9, stroke.size = 0) + ggplot2::ggtitle(chosen)
print(p)
```

```text
 1  2  3  4  5  6  7  8
68 51 75 62 68 55 83 36
```

想画右图，把第 3 步最后一段的 `chosen` 改成 `"P8"`，只需重跑那段和第 4 步。图和 UMAP 坐标都沿用原来的。P8 与[九类参考标签](../hesc/methods.zh-CN.md)最吻合。

| P6 · 8 群 | P8 · 9 群 |
| --- | --- |
| ![P6 的第 7 群有 83 个蓝色细胞](../hesc/seurat-p6.png) | ![P8 把其中 20 个细胞分入橙色的第 9 群](../hesc/seurat-p8.png) |

**UMAP 图**中每个点代表一个细胞，横纵轴是两个 UMAP 坐标，颜色代表群号。看左上角，P6 的第 7 群有 83 个细胞。换成 P8 后，63 个仍为蓝色，20 个变成橙色的第 9 群。其余各群的成员都没变。 [复现图中排版](../hesc/plot.R)

<a id="geometry"></a>

## 5. 用 clusterCrit 按自己选的几何指标挑分群

各群分得开吗？把**同一组细胞坐标**和**每个方案的一列群号**交给 [clusterCrit](https://cran.r-project.org/package=clusterCrit) 打分。分群已经由 MML 算好。这里用建图时的 10 个主成分衡量距离，UMAP 只用于展示。

### 先决定比较哪些方案

假设你预计最多有 12 群，这次就比较 2 到 12 群的方案。换数据时请根据研究问题调整范围。这组指标要求至少有两群，且群数小于细胞数。

```r
# x 是数值矩阵，按分群表的细胞顺序排列，每个细胞有 10 个主成分坐标。
x <- Embeddings(clustered, "pca")[fit$partitions$cell, 1:10, drop = FALSE]
# candidates 是数据框，只保留你想比较的分群方案。
candidates <- subset(scores, n_clusters >= 2 & n_clusters <= 12)
print(nrow(candidates))
stopifnot(nrow(candidates) > 0)
```

```text
[1] 27
```

975 种方案中有 **27 种**符合条件。这里筛选能省下评分时间。要缩短枚举时间，可以在[运行 MML 前设上限](#limits)。

### 每个方案只打一次分

| `metric` 怎么填 | 指标看什么 | 怎么选 |
| --- | --- | --- |
| `"CH"` · Calinski–Harabasz | 群间差异相对群内差异有多大 | 取最大 |
| `"DB"` · Davies–Bouldin | 各群是否紧凑，和最容易混淆的群是否分得开 | 取最小 |
| `"silhouette"` · 平均轮廓系数 | 细胞是否更接近自己所在的群 | 取最大 |
| `"Dunn"` · Dunn | 两群之间的最小距离相对于最大群内直径有多大 | 取最大 |

`clusterCrit::intCriteria()` 一次计算 CH、DB 和 Dunn。轮廓系数用 `cluster::silhouette()` 逐个细胞计算后取平均，与[仓库评分表](../hesc/methods.zh-CN.md)和 Python 的算法一致。用 `clusterCrit::getCriteriaNames(TRUE)` 查看更多可选指标。

```r
# distances 是 dist 对象，存放细胞两两之间的距离，所有方案共用。
distances <- dist(x)
# rows 是列表。循环每次为一种候选方案添加一个单行数据框。
rows <- list()
for (id in candidates$partition) {
  # id 是 "P6" 这样的字符串。groups 是这个方案对应的整数群号向量。
  groups <- as.integer(factor(fit$partitions[[id]]))
  # values 是 clusterCrit 返回的列表，含三个带名称的分数。
  values <- clusterCrit::intCriteria(
    x, groups, c("Calinski_Harabasz", "Davies_Bouldin", "Dunn")
  )
  rows[[id]] <- data.frame(
    partition = id, CH = values$calinski_harabasz,
    DB = values$davies_bouldin, Dunn = values$dunn,
    silhouette = mean(cluster::silhouette(groups, distances)[, "sil_width"])
  )
}
# geometry 是数据框，每行是一个候选方案，每个指标占一列。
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

### 改一行，选择你想用的指标

先用 `"CH"`。想换指标，只要改下面的 `metric`，重跑这一段。代码用未四舍五入的分数比较。

```r
# metric 是字符串，可填 "CH"、"DB"、"Dunn" 或 "silhouette"。
metric <- "CH"
# valid 是数据框，只保留所选指标得分为有限数值的方案。
valid <- geometry[is.finite(geometry[[metric]]), ]
stopifnot(nrow(valid) > 0)
# best 是数值。这四个指标中，只有 DB 取最小值。
best <- if (metric == "DB") min(valid[[metric]]) else max(valid[[metric]])
# winners 是数据框，保留全部并列最优的方案。
winners <- valid[valid[[metric]] == best, ]
print(winners$partition)
# 只有一个最优方案时，用它的编号作图。
if (nrow(winners) == 1) chosen <- winners$partition[1]
```

```text
[1] "P6"
```

CH 选出 **P6**。此时 `chosen` 已更新，直接重跑[第 4 步](#plot)即可画图。如果并列，请把 `chosen` 依次设为各个胜出方案的编号，分别画图。把指标换成 `"Dunn"` 就会看到 P1 和 P2 并列。

**如果你预计恰好有九群呢？** 把 `n_clusters >= 2 & n_clusters <= 12` 改成 `n_clusters == 9`，重跑第 5 步。符合条件的有六种方案，CH 选 P11，DB 选 P7。可以进一步检查分群有分歧的细胞及其标志基因。

**为什么要先定范围？** 如果比较 2 到 497 群的全部 974 种方案，DB 最低的是 P974。它分了 497 群，其中 496 群只有一个细胞。仅凭 DB 低，还不能确定这些群是否对应有意义的细胞类型。

<a id="limits"></a>

## 6. 缩短计算时间

分辨率只搜索到 1，保留最多八群的方案，使用至多两个工作线程。运行时会提示搜索范围是 [0, 1]。

```r
# small 是 Seurat 对象，保存限制范围后的结果。
small <- EnumerateLouvain(
  object = hesc, graph = "RNA_snn", k = 20, weights = "jaccard",
  r_max = 1, max_clusters = 8, workers = 2
)
print(nrow(MMLResults(small)$scores))
```

```text
[1] 6
```

剩下六种方案，P6 仍在其中。P8 需要更高的分辨率和九个群，因此会被排除。减小 `r_max` 能缩小搜索范围。降低 `max_clusters` 也能让 Simple Louvain 跳过部分计算。默认上限是 101 群。部分 Seurat 模式会先搜索，再按群数筛选。

<a id="seurat"></a>

## 7. 使用 Seurat Louvain 或 Leiden

按 Seurat 5.5 的编号选择算法。**无需填写 `resolution`。** 为了让示例快些跑完，`r_max = 1` 将搜索范围限定在从 0 到 1 的整个区间。去掉 `r_max` 就会在当前设置下搜索所有非负分辨率。将 `max_clusters` 设为 `Inf` 就能放开默认群数上限。

### Louvain

算法 1 是 Louvain。要用带多层细化的 Louvain，把编号改为 2。

```r
# lou_obj 是 Seurat 对象。seurat.control 是指定算法设置的列表。
lou_obj <- EnumerateLouvain(
  object = hesc, graph = "RNA_snn", k = 20, weights = "jaccard",
  r_max = 1, workers = 2, louvain_engine = "seurat",
  seurat.control = list(algorithm = 1)
)
# lou 是列表。其中的 scores 数据框每行是一种分群方案。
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

图和搜索范围保持不变，把算法编号改成 4。

```r
# lei_obj 是 Seurat 对象。seurat.control 是指定算法设置的列表。
lei_obj <- EnumerateLouvain(
  object = hesc, graph = "RNA_snn", k = 20, weights = "jaccard",
  r_max = 1, workers = 2, louvain_engine = "seurat",
  seurat.control = list(algorithm = 4)
)
# lei 是列表。其中的 scores 数据框每行是一种分群方案。
lei <- MMLResults(lei_obj)
print(nrow(lei$scores))
print(subset(lei$scores, is_max, select = c(partition, n_clusters, modularity)))
```

```text
[1] 7
  partition n_clusters modularity
7        P7          8  0.8633487
```

Louvain 得到六种方案，Leiden 得到七种。模块度最高的分别是 P6 和 P7。每次运行都会重新编号。想看 Leiden 的最高分方案，设 `fit <- lei` 和 `chosen <- "P7"`，再运行[第 4 步](#plot)。

<details>
<summary>和 Seurat 比较时要对齐哪些设置？</summary>

- **Louvain** · 对齐 SNN 图、细胞顺序、随机种子、启动次数、迭代上限和单例归并设置。默认模块度设置覆盖所有非负分辨率，Seurat 的第二种模块度设置只搜索 [0, 1]。
- **Leiden** · 算法 4 对应 Seurat 5.5 的 `leidenbase` 模块度路径（RBConfiguration）。优化时，每个正值矩阵项对应一条有向单位边。另行报告的经典模块度使用去掉自环的加权图。该模式不支持 igraph 后端或 CPM 目标。

MML 使用精确算术。接近平局时，Seurat 的浮点计算可能选中不同的群。每次运行都会单独编号，比较结果时请看细胞归属。

</details>

<a id="own"></a>

## 换成自己的数据

把 `hesc` 换成运行过 `FindNeighbors()` 的 Seurat 对象。用 `Graphs()` 查看图名，`k` 填建图时的 `k.param`。绘图需要已有的 `umap` 坐标。评分时选取实际用于建图的主成分。若群数改变，可去掉 `cols = colors`，让 Seurat 自动配色。

[准备自己的图](../../MML/README.md#7-use-your-own-data--换成自己的数据) · [免下载的 80 细胞练习](../../MML/README.md) · [教学数据说明](../hesc/README.md)

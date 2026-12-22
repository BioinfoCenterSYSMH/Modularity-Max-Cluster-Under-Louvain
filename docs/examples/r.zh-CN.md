# 用 R 和 Seurat 给 498 个细胞分群

[English](r.md) · [MML 首页](../../README.zh-CN.md) · [同一示例的 Python 版](python.zh-CN.md) · [完整脚本](first-run.R)

给这 498 个细胞分群时，模块度最高的方案把它们分成了 8 群。可要说哪种分法最接近原研究的细胞分类，答案却是 9 群。多出来的那一群，原来和哪些细胞在一起？我们先用 MML 找出各种分法，再把这两种结果画出来比较。

[安装](#install) · [运行脚本](#run) · [画图](#plot) · [换个指标](#geometry) · [减少计算量](#limits) · [Seurat Louvain 和 Leiden](#seurat) · [换成自己的数据](#own)

<a id="先安装-mml-和所需的-r-包"></a>
<a id="install"></a>

## 安装 R 版 MML

完整示例已在 Windows 11 x64 上测试，使用 R 4.6.2、MML 0.3.1.9080、SeuratObject 5.4.0、Seurat 6.0.1、clusterCrit 1.3.0 和 cluster 2.1.8.3。Windows 免编译包无需 Rtools，RStudio 可选。

展开下面**一种**安装方法，在 R 控制台里运行其中的命令。如有提示，请选择一个 CRAN 镜像。只想运行[主页的内置核验](https://bioinfocentersysmh.github.io/Modularity-Max-Cluster-Under-Louvain/index.zh-CN.html?code=r#code)，装好 MML 及其运行依赖（包括 SeuratObject）就够了。安装后用 `library(MML)` 确认能够加载。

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

**要跟着教程画图和评分**，请继续安装下面的包。即使安装命令执行完毕，也要检查这些包能否加载。

```r
install.packages(c("Seurat", "clusterCrit", "cluster"))
packages <- c("MML", "Seurat", "clusterCrit", "cluster")
loaded <- vapply(packages, requireNamespace, logical(1), quietly = TRUE)
print(loaded)
stopifnot(all(loaded))
```

四项都应为 `TRUE`。如果出现 `FALSE`，把 `library(Seurat)` 里的包名换成加载失败的包名，运行后查看报错。

即使四项均为 `TRUE`，也请检查安装警告，单独补装下载失败的间接依赖。例如，若 `utf8` 下载超时，在 R 里依次运行 `options(timeout = 300)` 和 `install.packages("utf8")` 单独重试。若有其他包因此未能安装，再补装这些包，然后从 `packages <-` 那行重新检查。若需重装 MML，请沿用上面选定的安装方法。

<a id="run"></a>

## 运行完整示例

请先按[安装步骤](#install)装好 MML、Seurat、clusterCrit 和 cluster。新建一个空文件夹，与 Python 版分开存放。打开 [first-run.R](first-run.R)，用 GitHub 的 **Download raw file** 按钮把脚本下载到这里。在这个文件夹里打开终端，用刚才安装包的同一版本 R 运行以下命令。

```sh
Rscript first-run.R
```

如果终端找不到 `Rscript`，可以打开 R 或 RStudio，把工作目录设为脚本所在的文件夹，用 `getwd()` 确认，再运行 `source("first-run.R", encoding = "UTF-8")`。

每次运行都需要从 GitHub 下载数据。预期得到 **975 种分群、992 个区间**和两张图（`mml-P6.png`、`mml-P8.png`），并看到 **20 个细胞**从第 7 群转入第 9 群。脚本把图片保存到当前文件夹后，会继续评分并运行其他算法。已有的同名图片会保留。需要重新出图时，请换一个新文件夹。

**如果想逐步运行**，请在同一个 R 会话里依次执行下文的代码。每段代码后的输出供核对。行首的 `[1]` 表示这一行从第 1 个元素开始。

<a id="1-读入示例看看图在哪里"></a>

## 1. 读入数据，找到分群用的 SNN 图

这次不用从头建图。[示例文件](../hesc/README.md)里已经有了分群用的共享近邻图（SNN）、后面打分要用的 10 个主成分，以及画图用的 UMAP 坐标。下面这段代码会先下载文件，自动[核对校验值](../hesc/README.md#checksums)，再用 `readRDS()` 读入数据。在 R 里，`<-` 的意思是把右边的结果存到左边的变量里。

```r
library(Seurat)
library(MML)

# url 和 path 都是字符串。前者是下载地址，后者是临时文件的路径。
url <- "https://raw.githubusercontent.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/9b553c25c2057c2d5b9ffee9b991c1ead2575253/docs/hesc/hesc.rds"
path <- tempfile(fileext = ".rds")
download.file(url, path, mode = "wb", quiet = TRUE)
# expected 是字符串，存着原文件的 SHA-256 校验值。用它检查下载的文件是否完整。
expected <- "f91ce558b11f5e15e03001556028b973bbb7ed6f95dfafbe7512c375db82a78c"
if (digest::digest(file = path, algo = "sha256") != expected) {
  stop("The file does not match the tutorial. Download it again.")
}

# hesc 是 Seurat 对象，里面存着这 498 个细胞的数据、SNN 图和坐标。
hesc <- readRDS(path)
print(Graphs(hesc))
print(dim(hesc[["RNA_snn"]]))
```

```text
[1] "RNA_snn"
[1] 498 498
```

看第一行，这张图叫 `RNA_snn`。第二行的两个 498 对应矩阵的行数和列数。行和列代表的是同一批细胞。比如，第 1 行第 2 列的数值，就反映了前两个细胞的近邻有多少重合。

## 2. 用 `EnumerateLouvain()` 列出分群方案

把刚读进来的 Seurat 对象 `hesc` 和图名 `RNA_snn` 填进去。建图时，每个细胞都取了 20 个近邻，所以这里填 `k = 20`。至于最后分成几群，不用事先指定。`weights = "jaccard"` 会检查图中的权重是否符合这个近邻数对应的 Jaccard 相似度。

我们先不设上限。把 `r_max` 和 `max_clusters` 都设为 `Inf`，Simple Louvain 就会从 0 开始搜索所有非负分辨率，分成多少群都保留。

```r
# clustered 也是 Seurat 对象，里面多了这次的分群结果。
clustered <- EnumerateLouvain(
  object = hesc, graph = "RNA_snn", k = 20,
  weights = "jaccard", r_max = Inf, max_clusters = Inf
)

# fit 是个列表，前四项是数据框，最后一项是记录参数的列表。
fit <- MMLResults(clustered)
print(names(fit))
# scores 和 intervals 都是数据框。前者一行记一种分法，后者一行记一个分辨率区间。
print(nrow(fit$scores))
print(nrow(fit$intervals))
```

```text
[1] "partitions"     "intervals"      "scores"         "recommendation"
[5] "settings"
[1] 975
[1] 992
```

跑完 `EnumerateLouvain()`，得到的 `clustered` 仍然是一个 Seurat 对象，只是里面多了 MML 的结果。用 `MMLResults(clustered)` 把这部分取出来，存到 `fit` 里。`fit` 是个**列表**，比如想看评分表，就用 `fit$scores`。

再看输出的最后两行。**为什么只有 975 种分法，分辨率区间却有 992 个？** 因为同一种分法可能出现在几个不同的区间里。区间表每个区间记一行，评分表里同一种分法只记一次。

| 想查看的内容 | 类型 | 表里记了什么 |
| --- | --- | --- |
| `fit$scores` | 数据框 | 每行一种方案，列出群数和得分 |
| `fit$partitions` | 数据框 | 每行一个细胞，沿着这一行可以看它在不同方案里分到了哪一群 |
| `fit$intervals` | 数据框 | 每个分辨率区间对应哪种方案 |
| `fit$recommendation` | 数据框 | 模块度最高的方案之一，以及能得到它的一个分辨率 |
| `fit$settings` | 列表 | 图名、近邻数等运行参数 |

<a id="3-从评分表里挑一个方案"></a>

## 3. 看看哪种分法的模块度最高

先用 `head()` 看看评分表的前六行。这里有两列容易看混。`partition` 是方案编号，`n_clusters` 是群数。

```r
# scores 是个数据框，这里只取 fit$scores 里要看的四列。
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

拿最后一行来说，**P6 里的 6 是方案编号，旁边的 8 才是群数。** 它的 `is_max` 是 `TRUE`，说明在全部 975 种方案中，P6 的经典模块度最高。

这次正好在前六行就看到了 P6。换成自己的数据，最高分可能排在很后面。用 `subset(scores, is_max)` 就能把得分最高的方案都找出来，有并列的也会一起列出。

```r
# 取经典模块度 Q 最高的第一个方案，示例中为 P6。
chosen <- scores$partition[scores$is_max][1]
# fit$partitions 是数据框，每行一个细胞。看 P6 这一列，就知道各个细胞分到了哪一群。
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

左边是细胞名，右边是这个细胞在 P6 里的群号。比如第一个细胞和第五个细胞都标着 1，说明它们分在了同一群。

有了这列群号，就可以直接画图了。如果还想知道分辨率取哪些值会得到 P6，可以运行 `subset(fit$intervals, partition == chosen)`。

<a id="plot"></a>

<a id="4-用-dimplot-画出选中的分群"></a>

## 4. 用 `DimPlot()` 画图，比较两种分法

现在 `chosen` 里存的是 `"P6"`，所以我们取出 P6 这一列，按细胞名把群号填到 `mml_group` 里。这样即使两边的细胞顺序不一样，群号也不会填错。画图时，告诉 Seurat 按这一列着色就行。

```r
# labels 是一个整数向量，记下了每个细胞的群号，可以用细胞名来查。
labels <- setNames(fit$partitions[[chosen]], fit$partitions$cell)
# mml_group 是因子。按细胞名填入群号，画图时每一群用一种颜色。
clustered$mml_group <- factor(labels[colnames(clustered)])
print(table(clustered$mml_group))

# colors 是字符向量，按群号从 1 到 9 依次指定颜色。
colors <- c("#33A02C", "#6A3D9A", "#A6CEE3", "#E31A1C", "#B2DF8A",
          "#FB9A99", "#1F78B4", "#B15928", "#FF7F00")
if (nlevels(clustered$mml_group) > length(colors)) colors <- NULL

# 保存 PNG 并返回绘图对象。在 RStudio 里可以用 print(p) 查看。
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

第 7 群有 **83 个细胞**。这些细胞在 P8 里去了哪里？保留原来的图和 UMAP 坐标，再加一列 P8 的群号，逐个细胞对照。

**为什么选 P8 来比较？** 经典模块度（Q）衡量群内的连接比随机情况下强多少，得分最高的是 P6。调整兰德指数（ARI）衡量分群与原研究九类参考标签的吻合程度。[评分表](../hesc/partition-scores.csv)的 `ARI_reference` 列中，P8 的分数最高（0.973899），P6 为 0.930963。脚本根据这份排名画出 P8，统计细胞的去向，未重新计算 ARI。[评分方法与数据来源](../hesc/methods.zh-CN.md)

```r
# 评分表中 P8 的参考标签 ARI 最高，见 docs/hesc/methods.zh-CN.md。本脚本未重算 ARI。
pair <- fit$partitions[c("cell", "P6", "P8")]
labels8 <- setNames(pair$P8, pair$cell)
clustered$mml_P8 <- factor(labels8[colnames(clustered)])
p8 <- save_umap("mml_P8", "P8")

# 查看 P6 第 7 群的细胞在 P8 中分到了哪一群。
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

| P6 · 8 群 | P8 · 9 群 |
| --- | --- |
| ![P6 的第 7 群有 83 个蓝色细胞](../hesc/seurat-p6.png) | ![P8 把其中 20 个细胞分入橙色的第 9 群](../hesc/seurat-p8.png) |

看两张 UMAP 图的左上角。每个点代表一个细胞。同一个细胞在两张图里的位置一样，颜色由群号决定。左图那 83 个蓝点到了右图，有 63 个仍是蓝色，另外 20 个变成了橙色。多出来的第 9 群，就是从原来的第 7 群里分出来的。其余各群的成员都没变。[查看这两张图的完整绘图代码](../hesc/plot.R)

<a id="geometry"></a>

<a id="5-用-clustercrit-按自己选的几何指标挑分群"></a>

## 5. 用 clusterCrit 给不同的分群方案打分

刚才按模块度选出了 P6。如果换个标准，想看看同一群里的细胞挨得近不近、不同群之间隔得远不远，又该怎么选？

用 [clusterCrit](https://cran.r-project.org/package=clusterCrit) 就可以给已有的方案打分。每次都用同一批细胞的坐标，只换一列群号。这里算距离用的是建图时的 10 个主成分，前面的 UMAP 图只用来看分群结果。

<a id="先决定比较哪些方案"></a>

### 先想想，哪些方案值得比较？

比如，凭以往的经验，你估计这批细胞最多能分成 12 群，那就先比较 2 到 12 群的方案。12 只是这个例子里的上限，你可以按自己的研究问题来定。要算下面这组指标，至少得有两群，也不能每个细胞都单独成群。

```r
# x 是数值矩阵。行按分群表里的细胞顺序排列，10 列对应 10 个主成分。
x <- Embeddings(clustered, "pca")[fit$partitions$cell, 1:10, drop = FALSE]
# candidates 是筛选后的数据框，里面是接下来要比较的方案。
candidates <- subset(scores, n_clusters >= 2 & n_clusters <= 12)
print(nrow(candidates))
stopifnot(nrow(candidates) > 0)
```

```text
[1] 27
```

筛完以后，975 种方案里只有 **27 种**需要打分。因为 MML 已经把分群方案都算出来了，这样筛只能节省打分的时间。如果一开始就知道最多想分多少群，可以[在运行 MML 前设好上限](#limits)。

<a id="每个方案只打一次分"></a>

### 给这 27 种方案逐一打分

| `metric` 可以填什么 | 衡量的是什么 | 怎样算好 |
| --- | --- | --- |
| `"CH"` · Calinski–Harabasz | 和群内的差异相比，各群之间的差异有多大 | 越大越好 |
| `"DB"` · Davies–Bouldin | 每个群有多紧凑，和最容易混淆的那个群隔得有多远 | 越小越好 |
| `"silhouette"` · 平均轮廓系数 | 平均来看，细胞离自己所在的群更近，还是离最近的其他群更近 | 越大越好 |
| `"Dunn"` · Dunn | 群与群之间的最短距离，除以所有群中最大的群内直径 | 越大越好 |

用 `clusterCrit::intCriteria()` 可以一次算出 CH、DB 和 Dunn 三个分数。平均轮廓系数单独算，先用 `cluster::silhouette()` 算出每个细胞的轮廓系数，再取平均。这和[示例评分表](../hesc/methods.zh-CN.md)及 Python 教程的算法一致。想看看 clusterCrit 还能算哪些指标，可以运行 `clusterCrit::getCriteriaNames(TRUE)`。

```r
# distances 是 dist 对象。细胞之间的距离算一次就够了，各种分法都能用。
distances <- dist(x)
# rows 是个列表。每算完一种方案，就往里放一个只有一行的数据框。
rows <- list()
for (id in candidates$partition) {
  # id 是方案编号（字符串），比如 "P6"。groups 是整数向量，记录每个细胞的群号。
  groups <- as.integer(factor(fit$partitions[[id]]))
  # values 是 clusterCrit 返回的列表，按指标名称就能取出相应的分数。
  values <- clusterCrit::intCriteria(
    x, groups, c("Calinski_Harabasz", "Davies_Bouldin", "Dunn")
  )
  rows[[id]] <- data.frame(
    partition = id, CH = values$calinski_harabasz,
    DB = values$davies_bouldin, Dunn = values$dunn,
    silhouette = mean(cluster::silhouette(groups, distances)[, "sil_width"])
  )
}
# geometry 是汇总得分的数据框。每行一种方案，第一列是编号，后面各列是得分。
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

<a id="改一行选择你想用的指标"></a>

### 按你关心的指标选方案

看上表最后一行，P6 的 CH 约为 172.76。在这 6 行里，它的 CH 最高。把其余 21 种也算上呢？下面的代码会用未经四舍五入的分数比较全部 27 种方案。要换指标，只需改 `metric` 这一行，再运行这一段。

```r
# metric 是字符串，可填 "CH"、"DB"、"Dunn" 或 "silhouette"。
metric <- "CH"
# valid 是数据框，已去掉当前指标得分缺失或为无穷大的方案。
valid <- geometry[is.finite(geometry[[metric]]), ]
stopifnot(nrow(valid) > 0)
# best 是数值。这四个指标中，只有 DB 取最小值。
best <- if (metric == "DB") min(valid[[metric]]) else max(valid[[metric]])
# winners 是数据框，列出按这个指标选出的所有最优方案，包括并列的情况。
winners <- valid[valid[[metric]] == best, ]
print(winners$partition)
# 如果只有一种方案得分最好，就把它的编号存到 chosen 里，方便画图。
if (nrow(winners) == 1) chosen <- winners$partition[1]
```

```text
[1] "P6"
```

结果还是 **P6**。它的编号已经存进 `chosen`，重跑[第 4 步](#plot)的第一段代码就能画图。你也可以把 `metric` 改成 `"Dunn"` 试试。这时会看到 P1 和 P2 并列第一。代码会保留这两个结果。把 `chosen` 分别改成 `"P1"` 和 `"P2"`，就能对照着看两张图。

**如果只看分成 9 群的方案呢？** 把 `n_clusters >= 2 & n_clusters <= 12` 改成 `n_clusters == 9`，再做一遍第 5 步。同样是 9 群，也有 6 种分法。P11 的 CH 最高，P7 的 DB 最低。可以把这两列群号放在一起，看看哪些细胞分得不一样，再回头看看它们的标志基因。

**为什么要先定一个大致的范围？** 举个极端的例子。如果把 2 到 497 群的 974 种方案都拿来比，DB 最低的是 P974。可它把 498 个细胞分成了 497 群，其中 496 群都只有一个细胞。光凭 DB 最低，很难说每一群都代表一种细胞类型。

<a id="limits"></a>

<a id="6-缩短计算时间"></a>

## 6. 数据量大时，怎样少算一些？

如果你只关心分辨率从 0 到 1、群数不超过 8 的结果，可以在调用 MML 时就把这两个条件写进去。这里还设了 `workers = 2`，最多用两个工作线程。运行时看到 `[0, 1]` 的提示，说明分辨率上限已经生效。

```r
# small 是 Seurat 对象，保存这次设了上限的分群结果。
small <- EnumerateLouvain(
  object = hesc, graph = "RNA_snn", k = 20, weights = "jaccard",
  r_max = 1, max_clusters = 8, workers = 2
)
print(nrow(MMLResults(small)$scores))
```

```text
[1] 6
```

这次只剩 6 种方案。P6 还在，P8 却不见了。原因很简单，P8 分了 9 群，分辨率也要高于 1 才会出现。哪怕只设其中一个上限，也会把它排除掉。

调低 `r_max` 可以缩小搜索范围。用 Simple Louvain 时，调低 `max_clusters`（默认值为 101）也能省去一部分计算。在部分 Seurat 模式下，MML 会先算完再按群数筛选，这时限制群数未必会更快。

<a id="seurat"></a>

<a id="7-使用-seurat-louvain-或-leiden"></a>

## 7. 怎么沿用 Seurat 的 Louvain 或 Leiden 算法？

这里的算法编号沿用 Seurat 5.5。分群由 MML 执行，本次测试用 Seurat 6.0.1 画图。**这里不用填 `resolution`。** 例子里的 `r_max = 1` 是为了让你快些看到结果。MML 会把 0 到 1 之间的分辨率都考虑进去，并不只算分辨率等于 1 的情形。

要搜索所有非负分辨率，删去 `r_max = 1` 即可。如果连群数也不想限制，就把 `max_clusters` 设为 `Inf`。

### Louvain

普通 Louvain 选 `algorithm = 1`。如果你在 Seurat 里用的是带多层细化的 Louvain，把 1 改成 2 即可。

```r
# lou_obj 是 Seurat 对象。用 seurat.control 这个列表指定算法和参数。
lou_obj <- EnumerateLouvain(
  object = hesc, graph = "RNA_snn", k = 20, weights = "jaccard",
  r_max = 1, workers = 2, louvain_engine = "seurat",
  seurat.control = list(algorithm = 1)
)
# lou 是列表。数一数 lou$scores 这个数据框有几行，就知道有几种分法了。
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

换成 Leiden 也用刚才那张图，分辨率范围照旧，只把算法编号改成 4。

```r
# lei_obj 是 Seurat 对象。用 seurat.control 这个列表指定算法和参数。
lei_obj <- EnumerateLouvain(
  object = hesc, graph = "RNA_snn", k = 20, weights = "jaccard",
  r_max = 1, workers = 2, louvain_engine = "seurat",
  seurat.control = list(algorithm = 4)
)
# lei 是列表。数一数 lei$scores 这个数据框有几行，就知道有几种分法了。
lei <- MMLResults(lei_obj)
print(nrow(lei$scores))
print(subset(lei$scores, is_max, select = c(partition, n_clusters, modularity)))
```

```text
[1] 7
  partition n_clusters modularity
7        P7          8  0.8633487
```

在这个范围内，Louvain 找到了 6 种分法，Leiden 找到了 7 种。按模块度选，前者选中 P6，后者选中 P7。想把 Leiden 的结果画出来，先运行 `fit <- lei` 和 `chosen <- "P7"`，再运行[第 4 步](#plot)的第一段代码。

<details>
<summary>想和 Seurat 的结果做比较，哪些设置要保持一致？</summary>

- **Louvain** · 先确认用的是同一张 SNN 图，细胞顺序也相同。随机种子、随机启动次数、迭代上限，以及怎样处理只有一个细胞的群，都要保持一致。默认的模块度函数支持所有非负分辨率。如果用 Seurat 的第二种模块度函数，搜索范围就只有 [0, 1]。
- **Leiden** · 算法 4 对应 Seurat 5.5 中用 `leidenbase` 优化模块度的做法（RBConfiguration）。分群时，矩阵里的每个正值都代表一条权重为 1 的有向边。给分群方案计算经典模块度时，则用原来的加权图，去掉自环。这个模式不适用于 igraph 后端或 CPM 目标函数。

MML 用精确算术，Seurat 用浮点数计算。两个候选群的得分非常接近时，一点点舍入误差就可能让细胞分到不同的群里。每次运行还会重新给方案编号，所以比较两次结果时，最好直接看哪些细胞分在了一起。

</details>

<a id="own"></a>

## 换成自己的数据

每次运行都会重新给方案编号。画图时只需运行[第 4 步](#plot)的第一段代码。第二段专门比较本例的 P6 和 P8，可以跳过。

在自己的数据上做完 `FindNeighbors()`，就可以用得到的 Seurat 对象替换示例里的 `hesc`。先用 `Graphs()` 看看图叫什么，再把建图时用的 `k.param` 填到 `k` 里。

打分时，选你当初建图用的那些主成分。画图前，确认对象里已有 `umap` 坐标。群数和示例不同的话，去掉 `cols = colors`，就可以让 Seurat 自动配色。

[准备自己的图](../../MML/README.md#7-use-your-own-data--换成自己的数据) · [免下载的 80 细胞练习](../../MML/README.md) · [教学数据说明](../hesc/README.md)

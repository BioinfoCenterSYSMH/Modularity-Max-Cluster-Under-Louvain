# MML

[English](README.md) · **简体中文**　|　[R](#r) · [Python](#python) · [数学证明与运行时间](#数学证明与运行时间) · [下载](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/latest)

## 扫了一遍分辨率，还是没找到预期的细胞亚型？

根据标志基因，你怀疑一小群细胞属于同一个亚型。用 Seurat 依次试了 `0.1、0.2、0.3、…、1`，前一个分辨率把它们并进了大群，后一个又把它们拆散了。**中间是不是漏掉了更合适的分群？**

改用 `0.05、0.10、0.15、…、1`，计算次数翻了一倍。步长要缩小到多少才够？还有，为什么要停在 1？

以 MML 自带的人胚胎干细胞分化数据为例，里面有 **498 个细胞**。固定同一张共享近邻图（SNN）和同一种 Simple Louvain 算法，只改变分辨率。

| 尝试的分辨率 | 找到的不同分群方案 |
| --- | ---: |
| 0.1、0.2、…、1 | 1 种 |
| 0.05、0.10、…、1 | 2 种 |
| 0 到 1 之间的所有分辨率，含两端 | **6 种** |
| 所有非负分辨率，不限群数 | **975 种** |

前两种做法都漏掉了在 `0.012` 附近出现的一种五群方案。与九类参考标签最吻合的方案则出现在 `2.9` 附近。[复现这组比较](docs/grid.zh-CN.md)

## 先列出所有候选方案，再挑选

**MML 能列出选定算法在不同分辨率下可能得到的每一种分群。** 输入的是 Seurat 的 `FindClusters()` 使用的 SNN 图。固定图、细胞顺序、算法设置和随机种子，MML 就能告诉你每个细胞分到了哪一群，以及在哪些分辨率下会得到这个方案。即使某个方案只出现于一个点，也会列出来。

在[下文给出的 Louvain 模型条件](#数学证明与运行时间)下，MML 能在多项式时间内覆盖 $0 \le r < \infty$。要保留全部结果，请把 `r_max` 和 `max_clusters` 都设为无穷大。默认最多保留 101 群。使用 Jaccard SNN 图时，可指定 `weights = "jaccard"` 和建图时的近邻数，严格核对图上的权重。默认的 `"auto"` 模式可能对权重作近似处理。

接下来，根据生物学问题选择评分方法。MML 已为每个方案算好**经典模块度**。你也可以用每个细胞的分群标签，在选定的低维空间计算轮廓系数或 Dunn 指数，结合表达计数计算 CDI，或根据标志基因在群间的差异设计评分。先确认指标是越大越好还是越小越好，再检查排名靠前的方案。

在上面的干细胞示例中，模块度最高的方案有 **8 群**，与参考标签最吻合的方案有 **9 群**。[比较得分和细胞归属](docs/hesc/methods.zh-CN.md)

## R

**安装 MML 0.3.1.9080**。从源码安装需要 R 4.2 或更新版本和 C++17 编译器。Windows 上使用 R 4.6 时可直接选下面的免编译方式。

```r
install.packages("remotes")
remotes::install_github(
  "BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain",
  ref = "v0.3.1.9080", subdir = "MML", upgrade = "never"
)
```

<details>
<summary>Windows x64 和 R 4.6 · 免编译安装</summary>

```r
install.packages(c("digest", "filelock", "Matrix", "parallelly",
                   "Rcpp", "SeuratObject", "withr"))
url <- "https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/download/v0.3.1.9080"
install.packages(paste0(url, "/MML_0.3.1.9080.zip"),
                 repos = NULL, type = "win.binary")
```

</details>

### 先用 10 个细胞试一次

包里自带示例数据，直接把下面几行复制到 R 里运行即可。

```r
library(MML)
obj <- VerifyLouvainExample("ten_cells")
fit <- MMLResults(obj)

subset(fit$intervals, partition == "P8")
subset(fit$scores, is_max)
fit$partitions[, c("cell", "P4", "P5")]
```

你会得到 **12 种分群**。P8 只在 `45/17` 这一个分辨率出现。P4 和 P5 都有三群，区别在于 `cell7` 分到了哪一群。P5 的模块度最高（0.40916）。运行 `obj$mml_group <- fit$partitions$P5` 可将它的标签写入 Seurat 对象。

### 怎样减少计算时间

如果只关心最多三群、分辨率不超过 1 的方案，可以用两个线程搜索这个范围。示例会返回五种分群。

```r
small <- EnumerateLouvain(obj, graph = "RNA_snn", k = 3L, weights = "jaccard",
                          r_max = 1, max_clusters = 3L, workers = 2L)
MMLResults(small)$intervals
```

`r_max` 控制分辨率上限，`max_clusters` 控制群数上限，后者能帮助 Simple 跳过部分计算。换成自己的数据时，用 `FindNeighbors()` 返回的对象替换 `obj`，填入实际图名，并将 `k` 设为建图时使用的 `k.param`。

### 在 R 中使用 Seurat Louvain 或 Leiden

上面的例子默认使用 Simple Louvain。要按 Seurat 5.5 的方式运行，请切换引擎，并使用与 `FindClusters()` 相同的算法编号。`1L` 是 Louvain，`2L` 是带多层细化的 Louvain，`4L` 是 Leiden。

```r
cluster_at <- function(algorithm) {
  out <- EnumerateLouvain(
    obj, graph = "RNA_snn", k = 3L, weights = "jaccard",
    louvain_engine = "seurat", max_clusters = Inf,
    seurat.control = list(algorithm = algorithm, resolution = 0.8,
                          random.seed = 0L, n.iter = 10L)
  )
  MMLResults(out)
}

louvain <- cluster_at(1L)
leiden  <- cluster_at(4L)
louvain$queries
leiden$query_idents
```

`resolution = 0.8` 只查询这一个位置，搜索范围仍由 `r_max` 决定。`queries` 告诉你命中了哪个方案，`query_idents` 给出逐个细胞的标签。若只需要 Seurat Louvain 的最终分群，可以在 `seurat.control` 中加上 `keep.raw = FALSE`，让算法更早按最终群数筛选。[R 使用指南](MML/README.md)

## Python

Python 包 `mml-clustering`（0.3.1b13）可独立运行，无需安装 R。使用 Python 3.10 及以上版本，在 Windows x64 或 Linux x86-64（glibc 2.28 及以上）的终端中运行下面的命令。[其他平台和源码安装](python/README.zh-CN.md)

```sh
python -m pip install -r https://raw.githubusercontent.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/v0.3.1.9080/python/wheels.txt
```

### 运行同一个 10 细胞示例

```python
from mml_clustering import load_example, enumerate_louvain

snn, cells, k = load_example("ten_cells")
fit = enumerate_louvain(snn, cell_names=cells, k=k, max_clusters=float("inf"))

print(fit.intervals.query("partition == 'P8'"))
print(fit.scores.loc[fit.scores["is_max"]])
print(fit.partitions[["cell", "P4", "P5"]])
```

同样得到 12 种分群。P8 的左右端点都是 `45/17`，且两端都包含在内。`fit.partitions["P5"]` 是模块度最高的方案中每个细胞的标签。

### 怎样减少计算时间

```python
small = enumerate_louvain(snn, cell_names=cells, k=k, weights="jaccard",
                          r_max=1, max_clusters=3, workers=2)
print(small.intervals)
```

两个上限都包含边界。调低 `r_max` 可缩短搜索范围。调低 `max_clusters` 也可能为 Simple 节省计算，在 Python 的 Seurat 引擎里则用于筛选输出。要保留全部方案，设置 `r_max=float("inf")` 和 `max_clusters=float("inf")`。

### 在 Python 中使用 Seurat Louvain 或 Leiden

算法编号与 Seurat 相同。用 `1` 运行 Louvain，改为 `2` 可增加多层细化，用 `4` 运行 Leiden。下面两次调用都查询分辨率 0.8 处的结果。

```python
def cluster_at(algorithm):
    return enumerate_louvain(
        snn, cell_names=cells, k=k, weights="jaccard",
        louvain_engine="seurat", max_clusters=float("inf"),
        seurat_control={"algorithm": algorithm, "resolution": 0.8,
                        "random_seed": 0, "n_iter": 10},
    )

louvain = cluster_at(1)
leiden = cluster_at(4)
print(louvain.queries)
print(leiden.query_idents)
```

分析自己的数据时，可传入按细胞顺序排列的 SciPy 稀疏矩阵，也可传入把 SNN 图保存在 `adata.obsp` 中的 AnnData 对象。[Python 与 AnnData 指南](python/README.zh-CN.md)

### 和 Seurat 比较时要对齐哪些设置？

- **Louvain** · 对齐 SNN 图、细胞顺序、随机种子、启动次数、迭代上限和单例归并设置。默认模块度设置覆盖所有非负分辨率，Seurat 的第二种模块度设置只搜索 [0, 1]。
- **Leiden** · 算法 4 对应 Seurat 5.5 的 `leidenbase` 模块度路径（RBConfiguration）。优化时，每个正值矩阵项对应一条有向单位边。另行报告的经典模块度使用去掉自环的加权图。该模式不支持 igraph 后端或 CPM 目标。

MML 使用精确算术。接近平局时，Seurat 的浮点计算可能选中不同的群。每次运行都会单独编号，比较结果时请看细胞归属。

## 数学证明与运行时间

**分辨率连续变化，为什么有限次计算就能找全？** 一个细胞在两个群之间做选择时，每个群的得分都可以画成一条随分辨率变化的直线。两条线相交时，细胞的选择就可能改变。MML 分别检查交点和两侧的区间。10 个细胞示例里的 P8 就是这样找到的。

对近邻数固定的 Jaccard SNN 图，可以证明，所有可能的交点数和相邻交点间需要的计算量，都有关于细胞数的多项式上界。这里要固定访问和打破平局的规则。对 Seurat Louvain，还要固定随机种子、启动次数和迭代上限。这个上界描述参考算法。实际耗时还取决于搜索范围和图上有多少次选择发生变化。

[Simple Louvain 数学证明](docs/MATHEMATICAL_PROOF.md) · [Seurat Louvain 中文证明](docs/seurat/POLYNOMIAL.zh-CN.md) · [Lean 证明与 Leiden 模型](proofs/README.md)

![四种搜索设置下，MML 处理 1,000 到 40,000 个成纤维细胞的用时](docs/benchmarks/runtime.zh-CN.png)

**设上限能节省多少时间？** 以 40,000 个细胞为例，全范围、不限群数平均需要 **5 小时 40 分钟**。保留最多 101 群的方案后，平均用时降至 **1 小时 6 分钟**。如果只搜索到分辨率 1，平均用时为 **2 分 31 秒**，但只在 1 以上出现的分群也就不在结果中了。

计时采用 MML 的 Simple Louvain 引擎和 8 个工作线程。每种规模使用取自[成纤维细胞图谱](https://doi.org/10.1038/s41586-021-03549-5)的 5 张 SNN 图，从图载入后开始计时。点为均值，误差线表示上下各一个标准差，横纵轴均为对数刻度。[计时数据与设置](docs/benchmarks/README.md)

## 作者

[王俊博（Junbo Wang）](mailto:1124315977@qq.com) · [李国斌（Guobin Li）](mailto:434471183@qq.com) · [廖建友（Jianyou Liao）](mailto:liaojy3@mail.sysu.edu.cn)

三位作者对报告的结果共同负责。论文正在撰写中，引用本项工作前请联系作者。

[提问与反馈](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/issues) · [仓库许可证](LICENSE) · [R 包许可证](MML/inst/COPYING) · [Python 包许可证](python/COPYING)

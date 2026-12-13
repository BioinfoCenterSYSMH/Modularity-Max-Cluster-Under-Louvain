# MML

[English](README.md) · **简体中文**　|　[R 入门](#r) · [Python 入门](#python) · [数学证明与运行时间](#数学证明与运行时间) · [下载](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/latest)

## 做单细胞分析时，你也在反复调分辨率吗？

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

在[下文给出的 Louvain 模型条件](#数学证明与运行时间)下，MML 能在多项式时间内覆盖 $0 \le r < \infty$。上面的 975 种结果来自不限群数的 Simple Louvain。MML 默认最多保留 101 群，下面的两个入门示例都显式放开了这个上限。

接下来，根据生物学问题选择评分方法。MML 已为每个方案算好**经典模块度**。你也可以用每个细胞的分群标签，在选定的低维空间计算轮廓系数或 Dunn 指数，结合表达计数计算 CDI，或根据标志基因在群间的差异设计评分。先确认指标是越大越好还是越小越好，再检查排名靠前的方案。

在上面的干细胞示例中，模块度最高的方案有 **8 群**，与参考标签最吻合的方案有 **9 群**。[比较得分和细胞归属](docs/hesc/methods.zh-CN.md)

## R

**这次要做什么？** 从 80 个血液细胞出发，找出不同的分群方案，选一套，把每个细胞的群号存回去。示例数据来自安装 MML 时一并安装的 `SeuratObject` 包。[完整 R 脚本](docs/examples/first-run.R) · [R 详细指南](MML/README.md)

### 先安装 MML，只需一次

下面两种方式**选一种**，点击展开，把代码复制到 RStudio 或 R 的控制台运行。安装好 MML 0.3.1.9080 后，在同一个窗口按顺序做下面四步。每一步先给代码，再展示运行结果，只需复制代码。输出开头的 `[1]` 是 R 打印时用的位置标记。

<details>
<summary>Windows x64，R 4.6.x · 安装免编译包</summary>

```r
install.packages(c("digest", "filelock", "Matrix", "parallelly",
                   "Rcpp", "SeuratObject", "withr"))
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

### 1. 先看看输入是什么

Seurat 把细胞、测量数据和分析结果放在一个对象里。我们把这个对象叫作 `pbmc`。在 R 里，`<-` 把右边的结果存到左边的名字下，`library(MML)` 加载 MML 包，`::` 表示去哪个包里找数据或函数。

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

`Graphs()` 列出对象里的图名。这里只有一张，叫 `RNA_snn`。`dim()` 查看图的大小。`80 80` 表示图有 80 行、80 列，行和列对应同一批 80 个细胞。表格里每个数表示两个细胞通过共同近邻建立的联系有多强。

已经在用 Seurat？可以接在 `FindNeighbors()` 之后，使用原本准备交给 `FindClusters()` 的对象。如果手上只有基因与细胞的表达计数矩阵，需要[先构建近邻图](MML/README.md#7-use-your-own-data--换成自己的数据)。

### 2. 调用 `EnumerateLouvain()`，取出分群结果

现在固定这张图，用 Simple Louvain 搜索所有非负分辨率。示例建图时为每个细胞取了 **30 个近邻**，所以这里写 `k = 30`。这个数与最终分成几群是两回事。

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

- `object` 指定 Seurat 对象，`graph` 指定里面的图。换成自己的数据时，`k` 填建图时 `FindNeighbors()` 用的 `k.param`。
- `weights = "jaccard"` 让 MML 检查图上的权重是否符合这个近邻数对应的 Jaccard 计算规则。省略这个参数时使用 `"auto"`，可能对权重作近似处理。
- `r_max` 控制分辨率上限，`max_clusters` 控制群数上限。`Inf` 表示不设上限。省略 `max_clusters` 时默认最多保留 101 群。

**`fit` 到底是什么？** `EnumerateLouvain()` 返回一个带有分析结果的 Seurat 对象。我们把它存成 `clustered`，原来的 `pbmc` 保持不变。再用 `MMLResults(clustered)` 取出结果，得到一个 R 列表，给它起名叫 `fit`。`names(fit)` 列出里面的内容，用 `$` 可以打开其中一项。

| 在 R 里输入 | 你能看到什么 |
| --- | --- |
| `fit$scores` | 每行一种分群方案，列出群数和模块度 |
| `fit$partitions` | 每行一个细胞，每个方案占一列，列里的数是群号 |
| `fit$intervals` | 每个方案在哪些分辨率区间出现 |
| `fit$recommendation` | 一个模块度最高的方案，以及能得到它的一个分辨率 |
| `fit$settings` | 本次用了哪张图、多少个近邻和哪些参数 |

`nrow()` 可以数一张表有多少行。我们找到了多少种分群？

```r
nrow(fit$scores)
nrow(fit$intervals)
```

```text
[1] 111
[1] 117
```

共有 **111 种分群方案，分布在 117 段区间**。同一个方案可以在不同区间重复出现。

### 3. 选出一种分群方案

这次先按经典模块度选。第一行代码只保留四列，方便查看。`head()` 默认显示前六行。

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

看上面预览中的最后一行。**P6 是第六种方案，它把细胞分成了三群。** `is_max` 为 `TRUE`，说明它的模块度在全部 111 种方案中最高。换一批数据，最高分可能在表格后面。运行 `subset(scores, is_max)` 就能找到全部最高分方案，包括并列的情况。

哪个分辨率能得到 P6？**取 1 就可以。** P6 出现在约 0.94283 到 1.04152 之间。[查看区间表，了解两端是否包含在内](MML/README.md#which-resolutions-produce-p6--什么分辨率会得到-p6)。

### 4. 查看每个细胞分到了哪一群

从分群表里取出 `P6` 这一列，先看前五个细胞。左边是细胞名，右边是该细胞在 P6 中的群号。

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

示例中的细胞顺序没有变，可以把这套群号直接存入 Seurat 对象的新列 `mml_group`，再用 `table()` 数一数每群有多少个细胞。

```r
clustered$mml_group <- fit$partitions$P6
table(clustered$mml_group)
```

```text
 1  2  3
36 19 25
```

第 1、2、3 群分别有 **36、19、25 个细胞**，加起来正好是 80 个。接下来可以按 `mml_group` 比较各群的标志基因表达，再判断它们可能是什么细胞类型。换成自己的数据时，请参考[按细胞名对齐标签](MML/README.md#4-save-the-labels--把分群写回-seurat)。

<details>
<summary>数据量大时，怎样缩短计算时间？</summary>

如果只关心最多三群的方案，可以把 `max_clusters` 设为 3。下例还把分辨率上限 `r_max` 设为 1，使用两个工作线程。看到 [0, 1] 的提示，说明搜索范围已经生效。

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

这次只剩六种候选方案。降低 `r_max` 能缩短搜索范围，降低 `max_clusters` 也能帮助 Simple 跳过部分计算。只有在你愿意放弃限制以外的方案时，才建议设上限。

</details>

<details>
<summary>怎样在 R 中使用 Seurat Louvain 或 Leiden？</summary>

继续用刚才的 80 个细胞，选择与 Seurat 5.5 对应的算法。**不用事先选分辨率。** MML 会搜索所有非负分辨率，列出不同的分群。默认上限是 101 群，这批数据只有 80 个细胞，所以不会因群数超限而漏掉方案。

**Louvain** 用 `algorithm = 1`。把 1 改成 2 可以增加多层细化。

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

第一行表示共找到 73 种方案。下面的表列出模块度最高的方案 P3，它把细胞分成了三群。

**Leiden** 用 `algorithm = 4`。只改算法编号，再按同样的步骤查看结果。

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

Leiden 找到 373 种方案。模块度最高的 P365 把细胞分成了两群。运行 `head(lei$partitions["P365"])` 可以查看前几个细胞的群号。每次运行都会为方案单独编号。

</details>

## Python

**这次要做什么？** 同样把 10 个细胞分成三群，两种方案会把相同的细胞分到一起吗？可以直接从这里开始，不必先运行 R 示例。[完整 Python 脚本](docs/examples/first-run.py) · [Python 与 AnnData 指南](python/README.zh-CN.md)

### 先安装 Python 包，只需一次

如果你使用 Windows x64 或 Linux x86-64（glibc 2.28 及以上），请准备 Python 3.10 或更新版本。在**终端**里运行下面的命令，Windows 可以用 PowerShell。它会安装独立运行的 Python 包 `mml-clustering` 0.3.1b13，无需安装 R。[其他安装方式](python/README.zh-CN.md)

```sh
python -m pip install -r https://raw.githubusercontent.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/v0.3.1.9080/python/wheels.txt
```

### 1. 读入一张图

现在可以打开 Python 笔记本，直接在代码单元里运行。如果使用终端，请输入 `python` 并按回车，看到 `>>>` 后再输入代码。接下来按顺序运行各段代码。`load_example()` 只负责读入数据，等号左边的三个名字分别保存图、细胞名和建图时使用的近邻数。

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

`snn` 是一张 10 行、10 列的表，行和列对应同一批细胞。`cells[:3]` 显示排在最前面的三个细胞名。最后的 3 说明建图时为每个细胞取了三个近邻。

### 2. 调用 `enumerate_louvain()`

把图和按相同顺序排列的细胞名传给函数。`weights="jaccard"` 会检查建图的近邻数与图上的权重是否相符。`k=k` 左边是参数名，右边是刚刚读到的数值 3。两处 `float("inf")` 分别让分辨率和群数不设上限。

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

Python 直接返回一个 `MMLResult` 对象，我们给它起名叫 `fit`。用点号可以查看其中一项。例如，`fit.scores` 是评分表，每行一种分群方案。`len(fit.scores)` 数出了 **12 种候选方案**。

### 3. 看哪个方案得分最高，在哪些分辨率下能得到它

`print()` 用来显示结果，`.head()` 默认取前五行。最左边从 0 开始的是行号。要在不同表里查找同一个方案，请看 `partition` 列中的编号。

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

P4 和 P5 都有三群。P5 的 `is_max` 为 `True`，说明它的经典模块度最高。`modularity_exact` 把同一得分写成精确分数。现在去区间表里找 P5。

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

看 P5 这一行，起点 `lower` 是 `81/92`，终点 `upper` 是 `243/136`。`lower_closed` 为 `True` 表示包含起点，`upper_closed` 为 `False` 表示不含终点。因此 **81/92 ≤ r < 243/136** 都能得到 P5，例如取 `r = 1`。`fit.recommendation` 给出一个推荐方案和对应的分辨率，`fit.settings` 保存这次运行的设置。

### 4. 看两种方案把哪些细胞分到了一起

从 `fit.partitions` 中取出 P4 和 P5 两列，先看前八个细胞。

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

看 **cell7**。在 P4 里它跟 cell8 同群，在 P5 里它跟 cell6 同群。只看群数，就看不出这个差别。

现在取出 P5 的所有群号，用 `value_counts()` 统计每群有多少个细胞，再用 `sort_index()` 按群号排列。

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

三个群分别有 4、3、3 个细胞。换成自己的数据时，`snn` 填细胞之间的对称关系矩阵，`cells` 填对应顺序的细胞名，`k` 填建图时的近邻数。[Python 详细指南](python/README.zh-CN.md)还演示了怎样保存成 CSV 文件、换用自己的 SciPy 矩阵，以及如何把结果写入 AnnData 对象。

<details>
<summary>怎样在 Python 中缩短计算时间？</summary>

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

这次用两个线程，搜索从 0 到 1，保留最多三群的方案。出现范围提示是正常的。调低 `r_max` 可缩短搜索范围。调低 `max_clusters` 也可能为 Simple 节省计算时间。Python 的 Seurat 引擎用它筛选最终结果。

</details>

<details>
<summary>怎样在 Python 中使用 Seurat Louvain 或 Leiden？</summary>

继续用刚才 10 个细胞的图。选好算法后，MML 会搜索所有非负分辨率。输出第一行是找到的方案数，下面的表列出所有模块度最高的方案。

**Louvain** 的算法编号是 1，改成 2 可以增加多层细化。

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

**Leiden** 的算法编号是 4。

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

Louvain 找到 8 种方案，Leiden 找到 7 种。Leiden 的 P4 和 P5 模块度并列最高。可以用 `print(leiden.partitions[["P4", "P5"]])` 比较每个细胞在这两种方案中的群号。

</details>

<details>
<summary>和 Seurat 比较时要对齐哪些设置？</summary>

- **Louvain** · 对齐 SNN 图、细胞顺序、随机种子、启动次数、迭代上限和单例归并设置。默认模块度设置覆盖所有非负分辨率，Seurat 的第二种模块度设置只搜索 [0, 1]。
- **Leiden** · 算法 4 对应 Seurat 5.5 的 `leidenbase` 模块度路径（RBConfiguration）。优化时，每个正值矩阵项对应一条有向单位边。另行报告的经典模块度使用去掉自环的加权图。该模式不支持 igraph 后端或 CPM 目标。

MML 使用精确算术。接近平局时，Seurat 的浮点计算可能选中不同的群。每次运行都会单独编号，比较结果时请看细胞归属。

</details>

## 数学证明与运行时间

**分辨率连续变化，为什么有限次计算就能找全？** 一个细胞在两个群之间做选择时，每个群的得分都可以画成一条随分辨率变化的直线。两条线相交时，细胞的选择就可能改变。MML 分别检查交点和两侧的区间。Python 的 10 细胞示例中，P8 只在精确分数 45/17 这个点上出现。即使把上限提高到 3，步长 0.05 的网格仍然会漏掉它。[查看 P8 的区间](python/README.zh-CN.md#4-查找能得到某个方案的分辨率)

对近邻数固定的 Jaccard SNN 图，可以证明，所有可能的交点数和相邻交点间需要的计算量，都有关于细胞数的多项式上界。这里要固定访问和打破平局的规则。对 Seurat Louvain，还要固定随机种子、启动次数和迭代上限。这个上界描述参考算法。实际耗时还取决于搜索范围和图上有多少次选择发生变化。

[Simple Louvain 数学证明](docs/MATHEMATICAL_PROOF.md) · [Seurat Louvain 中文证明](docs/seurat/POLYNOMIAL.zh-CN.md) · [Lean 证明与 Leiden 模型](proofs/README.md)

![四种搜索设置下，MML 处理 1,000 到 40,000 个成纤维细胞的用时](docs/benchmarks/runtime.zh-CN.png)

**设上限能节省多少时间？** 以 40,000 个细胞为例，全范围、不限群数平均需要 **5 小时 40 分钟**。保留最多 101 群的方案后，平均用时降至 **1 小时 6 分钟**。如果只搜索到分辨率 1，平均用时为 **2 分 31 秒**，但只在 1 以上出现的分群也就不在结果中了。

计时采用 MML 的 Simple Louvain 引擎和 8 个工作线程。每种规模使用取自[成纤维细胞图谱](https://doi.org/10.1038/s41586-021-03549-5)的 5 张 SNN 图，从图载入后开始计时。点为均值，误差线表示上下各一个标准差，横纵轴均为对数刻度。[计时数据与设置](docs/benchmarks/README.md)

## 作者

[王俊博（Junbo Wang）](mailto:1124315977@qq.com) · [李国斌（Guobin Li）](mailto:434471183@qq.com) · [廖建友（Jianyou Liao）](mailto:liaojy3@mail.sysu.edu.cn)

三位作者对报告的结果共同负责。论文正在撰写中，引用本项工作前请联系作者。

[提问与反馈](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/issues) · [仓库许可证](LICENSE) · [R 包许可证](MML/inst/COPYING) · [Python 包许可证](python/COPYING)

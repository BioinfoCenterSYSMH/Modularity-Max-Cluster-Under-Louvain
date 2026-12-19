# MML Python 使用指南

[English](README.md) · **简体中文** · [MML 首页](../README.zh-CN.md)

## 0.3.1b15 会按实际搜索范围估算内存

Windows x64 可用 `python -m pip install ./mml_clustering-0.3.1b15-py3-none-win_amd64.whl` 安装。下方历史链接保留旧版。b14 的接口示例和资源限制同样适用于此版。

使用 Simple Louvain 且指定分辨率上限时，单独预估和实际运行可传入相同的 `r_max`。实际运行会自动按用户设定的区间预估。

```python
from mml_clustering import load_example, memory_plan, enumerate_louvain
from scipy.sparse import triu

g, names, k = load_example("hesc")
options = dict(r_max="1", workers=4, memory_limit_mb=2048)
print(memory_plan(g.shape[0], triu(g, k=1).nnz, **options))
result = enumerate_louvain(g, k=k, cell_names=names, max_clusters=float("inf"), **options)
print(result.settings["memory_plan"])
```

有边的图包含 n 个细胞、m 条无向非自环边，分辨率上限 r 为有限正数时，初次按 `5 * min(n, ceil(sqrt(n)) + ceil(2*m*r/n))` 种划分预估。这个经验公式用平均度表示搜索范围的影响，并为零附近的变化留余量。全域仍按 5n 种估算，零分辨率或无边图按一种估算。可以用 `expected_partitions` 替换预估值。实际划分数可能高于估计。计算进程继续使用内存保护，必要时重试或细分区间。

磁盘模式下，先给已观察到的峰值留 25% 余量，再加上下一片的预计输出和增加一名工作线程的内存开销。若仍在预算内，下一片最多增加一个线程。遇到内存不足会降低后续各片的线程上限。提供历史记录时，会先核对任务、资源和实际运行信息，忽略无效记录。两个端点即使转成小数后看起来相同，也会按精确分数区分。磁盘模式支持超过 Python 默认整数转字符串位数限制的分数，保持全局设置不变。

## 0.3.1b14 测试版会根据可用内存调整计算方式

在 Windows x64 上运行 `python -m pip install ./mml_clustering-0.3.1b14-py3-none-win_amd64.whl` 安装本地包。有 C++17 编译器和含 Boost.JSON 的 Boost 头文件时，也可以在源码目录运行 `python -m pip install .`。下方旧版下载链接保留给需要复现原结果的用户。

```python
from mml_clustering import load_example, memory_plan, enumerate_louvain, open_result
from scipy.sparse import triu
g, cells, k = load_example("hesc")
print(memory_plan(g.shape[0], triu(g, k=1).nnz, workers=4, memory_limit_mb=1024))
options = dict(k=k, cell_names=cells, workers=4, max_clusters=float("inf"),
               memory_limit_mb=1024, output_dir="results")
a = enumerate_louvain(g, **options)
print(a.settings["memory_plan"])
b = enumerate_louvain(g, storage="disk", **options)
saved = open_result(b.settings["disk_directory"])
print(saved.partitions["P1"])
c = enumerate_louvain(g, history=[x.settings["memory_plan"] for x in (a,b)], **options)
```

预估时，非对角无向边只数一次。MML 读取可见的可用内存、进程限制和 CPU 配额，结合用户给定的**新增内存预算**（MiB），预留 20% 余量。有边的图默认按细胞数的五倍估计划分数。可用 `expected_partitions` 调整这个估计，实际枚举的划分数照常由算法决定。默认 `storage="auto"` 在内存预计够用时优先使用内存。如提供同一任务的历史记录，MML 从采样峰值满足当前预算的线程数和存储方式组合中，选择耗时中位数最小的方案。实际速度和峰值会有波动。

Simple Louvain 还可按分辨率分片写盘。初始切点参考边的临界值和区间宽度，或参考以前各片的耗时和输出列数。`disk_parts` 指定目标片数。每片开始前重新估算可用内存，调整线程数。内存紧张时，先减少线程重试，必要时再细分区间。合并时核对整列群号、精确分数和端点归属。成员表各列通过只读内存映射按需读取，使用期间请保留新生成的结果目录。一次转换所有列可能重新占用整张表的内存。分数和区间索引保留在内存中。完成后可从该目录重新打开结果。

Seurat 和 Leiden 保留内存中的原始与最终成员表，支持减少线程重试。所有引擎都可指定 `storage="memory"` 要求全程使用内存。独立计算进程在系统支持时设置 Windows 进程提交量或 Linux 地址空间限制，并采样监测实际占用。Python 本身的分配、隐藏的系统限制和其他作业的变化仍可能引起内存不足。可在 `settings["memory_plan"]` 查看实际运行记录、保护方式和重试次数。

## 旧版使用说明

**分辨率变了，分出来的群数却没变。哪些细胞换了群？** 我们用 MML 自带的 10 个细胞做个练习。先运行 `enumerate_louvain()`，再挑出两种都分成三群的方案，看看它们差在哪儿。最后选一种，把每个细胞的群号保存下来。整个练习不用另外下载数据。

想在 UMAP 图上比较两种分群方案，可以接着看[用 Scanpy 给 498 个细胞画图的例子](../docs/examples/python.zh-CN.md)。

## 安装

先确认你用的是 Python 3.10 或更高版本。在 Windows x64 上打开 PowerShell，在 Linux x86-64（glibc 2.28 或更高版本）上打开终端。运行下面的命令，pip 会根据[安装清单](wheels.txt)选择适合当前系统的安装包，并核对文件的哈希值。

```sh
python -m pip install -r https://raw.githubusercontent.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/v0.3.1.9080/python/wheels.txt
```

这里安装的是 Python 版 `mml-clustering`，它有自己的版本号 **0.3.1b13**。不用装 R，所需的 NumPy、SciPy 和 pandas 也会由 pip 一并装好。

<details>
<summary>按系统直接安装，或从源码编译</summary>

**Windows x64**

```sh
python -m pip install "https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/download/v0.3.1.9013-beta.13-mml/mml_clustering-0.3.1b13-py3-none-win_amd64.whl"
```

**Linux x86-64，glibc 2.28 或更高版本**

```sh
python -m pip install "https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/download/v0.3.1.9013-beta.13-mml/mml_clustering-0.3.1b13-py3-none-manylinux_2_28_x86_64.whl"
```

**从源码编译**需要支持 C++17 的编译器和 Boost 1.75 及以上版本的头文件，包括 JSON 和 Multiprecision。必要时可用 `CXX` 指定编译器，用 `BOOST_INCLUDEDIR` 指定包含 `boost/` 的目录。

```sh
python -m pip install "https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/download/v0.3.1.9013-beta.13-mml/mml_clustering-0.3.1b13.tar.gz"
```

</details>

## 1. 启动 Python，看看输入数据

在刚才的终端输入 `python`，按回车键。看到 `>>>` 就可以输入 Python 代码了。如果平时用 `python3` 启动 Python，安装时也要把命令里的 `python` 换成 `python3`。如果用的是 Jupyter 笔记本，选好装有 MML 的 Python 环境，再把代码粘贴到代码单元里运行。

**下面的代码请在同一个 Python 窗口或笔记本里依次运行。** `print()` 会显示括号里的内容。代码下面列出了运行结果，方便你对照，只复制代码就行。

```python
from mml_clustering import load_example, enumerate_louvain

# snn 是 SciPy 稀疏矩阵（scipy.sparse.csr_matrix），记录细胞间的连接强度。
# cells 是字符串列表（list），细胞名的顺序与矩阵的行、列一致。
# k 是整数（int），表示建图时使用的近邻数。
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

第一行导入了两个函数。我们先用 `load_example()` 读入示例数据。这一步还没开始分群。看等号左边，函数返回的三个值依次存到了 `snn`、`cells` 和 `k` 里。

| 变量 | 存了什么？ |
| --- | --- |
| `snn` | 共享近邻图（SNN），用 SciPy 稀疏矩阵表示。`(10, 10)` 表示矩阵有 10 行、10 列，行和列对应同一批细胞。要看两个细胞的连接有多强，就看对应行列交叉处的数值。 |
| `cells` | 按矩阵中的顺序排列的细胞名。`cells[:3]` 取出前三个。 |
| `k` | 建图时给每个细胞选的近邻数。这里的 3 指三个近邻，最终能分成几群还要看分群结果。 |

## 2. 调用核心函数，搜索分群方案

```python
# fit 是结果对象（MMLResult），保存了分群结果和本次运行的参数。
fit = enumerate_louvain(
    snn,
    cell_names=cells,
    k=k,
    weights="jaccard",
    r_max=float("inf"),
    max_clusters=float("inf"),
)
print(type(fit).__name__)
# fit.scores 是评分表（pandas.DataFrame），每行记录一个分群方案的得分。
# fit.settings 是字典（dict），记录本次实际使用的近邻数等设置。
print(len(fit.scores))
```

```text
MMLResult
12
```

第一个参数 `snn` 就是刚才读入的图。后面的参数都写明了名称。比如 `cell_names=cells`，等号左边的 `cell_names` 是函数的参数名，右边的 `cells` 是刚才读入的细胞名列表。`k=k` 也是这个意思，只是参数和变量碰巧都叫 `k`。

`weights="jaccard"` 会检查图中的权重是否符合这个近邻数对应的 Jaccard 相似度。`float("inf")` 表示无穷大。把两个上限都设为无穷大，默认的 Simple Louvain 算法就会搜索所有非负分辨率，保留所有群数的方案。

上面输出了两行。第一行 `MMLResult` 是 `fit` 的类型，第二行的 `12` 是评分表的行数。`fit.scores` 是一个 pandas 数据框（`DataFrame`），每行对应一种分群方案。所以用 `len(fit.scores)` 一数，就知道这次找到了 **12 种分群方案**。要看 `fit` 里的其他内容，也可以像下面这样在点号后面写上名称。

| 想知道什么？ | 看哪里？ |
| --- | --- |
| 哪个方案得分最高？ | `fit.scores` 是评分表，每行对应一种方案。 |
| 每个细胞分到了哪一群？ | `fit.partitions` 是分群表，每行对应一个细胞，每种方案的群号各占一列。 |
| 哪些分辨率能得到这个方案？ | `fit.intervals` 每行记录一个分辨率区间。同一种方案可能出现在好几个区间里。 |
| 要得到最高分方案，分辨率可以取多少？ | `fit.recommendation` 列出一种得分最高的方案和能得到它的一个分辨率。 |
| 这次用了哪些参数？ | `fit.settings` 是个字典，可以按参数名查值。例如，运行 `print(fit.settings["k_used"])` 就能查到近邻数。 |

## 3. 先看评分，再比较细胞归属

`.head()` 默认显示前五行。最左边从 0 开始的是行号。要在几张表里查同一种方案，用的是 P1、P2 这样的方案编号。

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

`partition` 是方案编号，`n_clusters` 告诉你这套方案把细胞分成了几群。`modularity` 和 `modularity_exact` 给出的都是经典模块度，前者用小数表示，后者用精确分数表示。模块度越高，说明跟模型预期相比，连接越集中在群内。

哪些方案的模块度最高？看 `is_max` 这一列，所有最高分方案都会标成 `True`。下面从**整张评分表**中筛出这些行，取出 `partition` 列里的方案编号。

```python
# best 是一列方案编号（pandas.Series），如果有并列第一的方案，会全部保留。
best = fit.scores.loc[fit.scores["is_max"], "partition"]
print(best.tolist())
```

```text
['P5']
```

P5 的模块度最高，约为 0.409160。往上看一行，P4 也把细胞分成了三群。两种分法有什么不同？把 P4 和 P5 两列并排放，先看前八个细胞。

```python
# fit.partitions 是分群表（pandas.DataFrame），记录每种方案里各个细胞的群号。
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

看 **cell7** 这一行。在 P4 里，它和 cell8 一起分到了第 3 群。换成 P5，它就和 cell6 一起分到了第 2 群。只看群数，容易漏掉这个差别。

## 4. 查找能得到某个方案的分辨率

```python
# fit.intervals 是区间表（pandas.DataFrame），每行记录一个分辨率区间和对应的分群方案。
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

看 P5 这一行。`lower` 和 `upper` 分别是区间的左右端点。看旁边的 `lower_closed` 和 `upper_closed` 就知道端点算不算在内，`True` 表示包含，`False` 表示不包含。所以分辨率大于或等于 81/92、同时小于 243/136，就能得到 P5。比如取 1 就可以。

再查一下 P8。这里用 `==` 判断 `partition` 列里的值是否等于 `"P8"`。

```python
print(fit.intervals.loc[fit.intervals["partition"] == "P8"])
```

```text
  partition  lower  upper  lower_closed  upper_closed  n_clusters
7        P8  45/17  45/17          True          True           5
```

P8 的左右端点都是 45/17，而且两端都包含在区间内。也就是说，**只有分辨率恰好等于 45/17 时，才会得到 P8**。即使每隔 0.05 试一次，一直试到 3，还是会漏掉它。

```python
# fit.recommendation 是只有一行的推荐表（pandas.DataFrame），列出一种最高分方案和对应的分辨率。
# .item() 从选中的列取出唯一的值。
print(fit.recommendation["representative_partition"].item())
print(fit.recommendation["representative_resolution"].item())
```

```text
P5
81/92
```

在这 10 个细胞的分群方案中，P5 的经典模块度最高。能得到 P5 的最小分辨率恰好是 81/92。如果最高分方案最先出现的区间不含左端点，推荐表会给出区间内的一个值。想按自己的标准打分，可以从 `fit.partitions` 里逐列取出群号。比如要取 P5 的群号，就写 `fit.partitions["P5"]`。[看看 498 个细胞在五种指标下的评分](../docs/hesc/methods.zh-CN.md)

## 5. 保存结果

先看文件会保存到哪里。第一行导入处理文件路径的 `Path`，接着用 `print(Path.cwd())` 显示当前文件夹。如果里面已有同名文件，记得先给下面的 CSV 文件换个名字。`index=False` 表示不另外保存行号，细胞名仍然在 `cell` 列里。

```python
from pathlib import Path

# Path.cwd() 返回路径对象（Path），指向当前文件夹。下面的 CSV 文件会保存在这里。
print(Path.cwd())
fit.partitions[["cell", "P5"]].to_csv("mml_p5.csv", index=False)
fit.scores.to_csv("mml_scores.csv", index=False)
fit.intervals.to_csv("mml_intervals.csv", index=False)
```

用表格软件打开 `mml_p5.csv`，就能查到每个细胞在 P5 里分到了哪一群。另外两个文件分别保存了 12 种方案的得分和对应的分辨率区间。

## 6. 减少计算时间

如果只关心 0 到 1 之间的分辨率，而且希望最多分成三群，可以这样设。下面把这次的结果存到 `small` 里，原来的 `fit` 还在，方便比较。

```python
# small 也是 MMLResult 对象，里面只保留符合这两个条件的方案。
small = enumerate_louvain(
    snn, cell_names=cells, k=k, weights="jaccard",
    r_max=1, max_clusters=3, workers=2,
)
print(len(small.scores))
```

```text
5
```

运行时会看到 `[0, 1]` 的提示，说明这次只在这个区间里搜索。符合条件的有五种方案。还记得前面的 P8 吗？它对应的分辨率和群数都超过了这次设的上限。

| 参数 | 怎样设置 |
| --- | --- |
| `r_max` | 分辨率上限，搜索时包含这个值。默认不设上限。想用精确分数，可以写成 `"1/3"` 这样的字符串。 |
| `max_clusters` | 群数上限，默认为 101。调低上限，Simple 有时能省去一部分计算。Python 版的 Seurat 引擎会按最终群数筛选结果。 |
| `workers` | 计算线程数。图较大时可尝试 2 或 4，设为 1 则使用单线程。 |

## 7. 使用 Seurat Louvain 或 Leiden

还是用刚才那张图。把 `louvain_engine` 设为 `"seurat"`，按 Seurat 5.5 的编号选好算法，就可以搜索所有非负分辨率了。你不用先选一个分辨率。这 10 个细胞最多分成 10 群，因此默认的 101 群上限不会排除任何方案。

### Louvain

选 1 就是 Louvain，选 2 则会在多个层次上进一步细化分群。先看 `scores` 的行数，了解一共找到了多少种方案，再筛出 `is_max` 为 `True` 的行，看看哪些方案得分最高。

```python
# louvain 是 Seurat Louvain 的结果对象（MMLResult），保存了所有符合条件的方案。
# seurat_control 是参数字典（dict），其中的 algorithm 指定算法。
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

MML 找到 8 种分群方案，其中 P4 的经典模块度最高。想知道每个细胞在 P4 里分到了哪一群，运行 `print(louvain.partitions["P4"])`。想查对应的分辨率区间，可以在 `print(louvain.intervals)` 的输出里找 P4。

### Leiden

把算法编号换成 4 就能用 Leiden。

```python
# leiden 是在同一张图上运行 Leiden 得到的结果对象（MMLResult）。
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

Leiden 找到了 7 种方案，P4 和 P5 的模块度并列最高。运行 `print(leiden.partitions[["P4", "P5"]])` 可以逐个细胞比较群号。每次运行都会重新给方案编号，所以比较不同算法的结果时，记得看具体哪些细胞分到了一起。想看那些单独成群的细胞在并入其他群之前的分群结果，可以查 `raw`。

<details>
<summary>进阶选读 · 以前用的分辨率对应哪个方案？</summary>

假如你之前在 Seurat 里用的分辨率是 0.8，想知道对应哪个方案，直接运行 `print(louvain.queries)` 就行。MML 默认会查一次 0.8（即 4/5）。这个例子里，0.8 对应 P3，模块度最高的却是 P4。用 `print(louvain.query_idents.head())` 还能查到分辨率为 0.8 时前几个细胞的群号。

要同时查几个分辨率，可以在 `seurat_control` 里加上 `"resolution": ["1/2", "4/5"]`。如果不需要查询，就设为 `"resolution": None`。这些设置都不影响 MML 能找到哪些方案。要限制搜索范围，用的是 `r_max`。

</details>

<details>
<summary>和 Seurat 比较时，哪些设置要保持一致？</summary>

- **Louvain** · 用同一张图，保持细胞顺序不变。还要核对随机种子 `random_seed`、启动次数 `n_start`、迭代上限 `n_iter`、是否合并只有一个细胞的群 `group_singletons`，以及模块度函数 `modularity_fxn`。第二种模块度函数的分辨率范围是 [0, 1]。也可以用 `n.start` 这样带点的参数名。
- **Leiden** · MML 对应 Seurat 通过 `leidenbase` 运行的 Leiden 算法，优化目标是 RBConfiguration。优化时，矩阵里每个大于零的值都对应一条权重为 1 的有向边。计算经典模块度时，MML 则使用去掉自环的加权图。小于 1 的随机种子按 1 处理。也可以按细胞顺序传入初始群号 `initial_membership`（从 1 开始）和节点大小 `node_sizes`。这个模式不支持 igraph 后端或 CPM 目标。

MML 用精确算术，Seurat 用浮点数计算。两个候选群的得分很接近时，两者可能选出不同的群。

</details>

## 8. 换用自己的图或 AnnData 文件

**用 SciPy 或 NumPy。** 把第 2 步里的 `snn` 换成自己的图。这里要用的是细胞之间的连接关系，只有基因表达矩阵还不够。可以传入非空、对称的稀疏矩阵或二维数组，权重必须是有限的非负数。行和列里的细胞顺序要一致，细胞名不能重复。注意，改变细胞顺序可能会影响分群结果。`k` 填建图时实际用的近邻数。

**用 AnnData（可选）。** 另开一个终端，切换到相同的 Python 环境，运行 `python -m pip install anndata`。再回到刚才的 Python 窗口，先用这 10 个细胞的图试一试。

```python
import anndata as ad
import pandas as pd

# adata 是单细胞数据对象（anndata.AnnData），里面有细胞信息和图。
# adata.obs 是细胞信息表（pandas.DataFrame），每行对应一个细胞。
adata = ad.AnnData(obs=pd.DataFrame(index=cells))
# adata.obsp 是按图名存取矩阵的映射。这里把这张图命名为 RNA_snn。
adata.obsp["RNA_snn"] = snn
print(list(adata.obsp))
```

```text
['RNA_snn']
```

换成自己的数据时，把上面以 `adata` 开头的两行换成 `adata = ad.read_h5ad("cells.h5ad")`。用 `list(adata.obsp)` 查看有哪些图，再把下面的 `graph` 换成你要用的 SNN 图名，`k` 填建图时的近邻数。Scanpy 的 `connectivities` 可能是用其他方法建的图。如果图中的权重是用其他方法计算的，可以展开下方的“选择图的权重”看看。

```python
# result 是结果对象（MMLResult），保存了对 adata 中这张图的分群结果。
result = enumerate_louvain(adata, graph="RNA_snn", k=k, weights="jaccard")
# adata.uns["mml"] 是个字典（dict），里面保存了结果表和参数设置。
result.store(adata)
# winners 存着得分最高的方案编号（pandas.Series），如果有并列第一的方案，会全部列出。
winners = result.scores.loc[result.scores["is_max"], "partition"]
print(winners.tolist())
```

```text
['P5']
```

MML 会从 `adata.obs_names` 读取细胞名。运行 `result.store(adata)` 后，结果表和参数就保存在 `adata.uns["mml"]` 里。如果计算时转换过图，转换后的图也会一起保存。要筛选细胞或给细胞重新排序，先完成这一步。

这里只找到一个最高分方案 P5。用自己的数据时，可以从输出的列表里选一个方案编号。如果有几个方案并列第一，先看看它们分别把哪些细胞分到了一起。如果列表为空，先检查一下输入的图和搜索上限。

```python
# chosen 是字符串（str），指定要保存哪个方案的群号。
chosen = "P5"
# labels 是一列群号（pandas.Series），可以按细胞名查找。
labels = result.partitions.set_index("cell")[chosen]
# adata.obs_names 是细胞名索引（pandas.Index），用来按原有细胞顺序排列群号。
# 新列 mml_group 是分类序列（pandas.Series），群号表示不同的类别。
adata.obs["mml_group"] = labels.reindex(adata.obs_names).astype("category")
print(adata.obs[["mml_group"]].head())
print(adata.obs["mml_group"].isna().sum())
```

```text
      mml_group
cell1         1
cell2         1
cell3         1
cell4         1
cell5         2
0
```

`set_index("cell")` 把细胞名设为索引，方便按名字查群号。`reindex(adata.obs_names)` 再把群号排成与 `adata` 中的细胞相同的顺序。最后输出的 0 表示每个细胞都找到了对应的群号。如果这个数大于 0，先核对细胞名再保存。

保存时换一个没用过的文件名，就能保留原文件。

```python
adata.write_h5ad("cells_with_mml.h5ad")
```

重新打开文件后，运行 `import json` 和 `json.loads(adata.uns["mml"]["settings_json"])` 即可查看设置。

<details>
<summary>选择图的权重</summary>

- `weights="auto"` 会从一组范围有限的 Jaccard 权重表里选一张，用表中的值近似表示矩阵对角线以外的正权重。如果把结果存为 `auto_fit`，可以用 `auto_fit.settings["auto_weights"]` 查看选表方法和近似误差，用 `auto_fit.auto_graph` 查看转换后的图。
- `weights="jaccard"` 要求图上的权重严格符合指定近邻数 `k` 对应的 Jaccard 相似度。
- `weights="stored"` 直接使用图中保存的双精度权重。这时要省略 `k`。

</details>

<details>
<summary>并行计算与计时</summary>

Simple 默认用 `split_points="auto"` 自动划分初始搜索区间。你也可以自己指定一组分割点，或设为 `None`，从一个区间开始搜索。Seurat 默认用 0.5、1 和 2 作为分割点，只取落在搜索范围内的值。

启用多个线程时，如果图中至少有 128 个细胞，且需要搜索的连通部分至少有 1,024 条边，Simple 就会从中抽取最多 4,096 条正权边，按搜索范围内单例阈值的分位数划分出最多 16 个初始区间。阈值有重复时，区间数可能会减少。如果只用一个线程、图较小，或者权重转成整数后总和达到 256 位，就从一个区间开始搜索。不同线程可以接着计算尚未完成的分支，沿用已有的分群、下一次访问的位置和精确的区间端点。

```python
# plan 是字典（dict），记录 Simple 如何把搜索任务分给各个线程。
plan = fit.settings["search_plan"]
print(plan["initial_plan"]["split_points"])
print(plan["scheduler"]["branch_jobs"])
print(plan["scheduler"]["worker_busy_seconds"])
```

`root_threshold_stays` 和 `root_multicell_stays` 记录的是访问细胞时，Simple 有多少次能确定该细胞在整个区间内都会留在原群。前者统计只有一个细胞的群，后者统计包含多个细胞的群。线程的工作时间包含评分时间。总用时还包括转换图、启动程序和整理结果表的时间。C++ 程序在本机运行，通过单独的临时目录交换数组。

</details>

<details>
<summary>用 R 的参考结果检查安装是否成功</summary>

```python
from mml_clustering import verify_example

# ten 和 hesc 都是结果对象（MMLResult），分别保存两个内置数据集的核验结果。
ten = verify_example("ten_cells")
hesc = verify_example("hesc")
print(len(hesc.scores), len(hesc.intervals))
```

两项检查都会比较所有群数下的分群结果，逐一核对每个细胞的群号、区间端点、得分和推荐结果。以 498 个细胞为例，放开群数上限，能找到 975 种分群方案，对应 992 个分辨率区间。沿用默认的 101 群上限，则保留 303 种方案。[验证记录](validation/README.md) · [Simple 完备性与多项式上界的 Lean 证明](../proofs/README.md)

</details>

王俊博、李国斌和廖建友共同开发了 MML。[GPL-3.0 许可证](COPYING)

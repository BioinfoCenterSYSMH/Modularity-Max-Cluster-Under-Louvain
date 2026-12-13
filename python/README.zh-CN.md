# MML Python 使用指南

[English](README.md) · **简体中文** · [MML 首页](../README.zh-CN.md)

**改变分辨率后，哪些细胞会换群？** 这份补充练习使用 MML 自带的 10 个细胞，无需另行下载数据。下面会一步步调用 `enumerate_louvain()`，比较两种都把细胞分成三群的方案，再把其中一种方案的标签保存下来。

想看更大数据集上的结果，可以试试[498 细胞 Scanpy 绘图教程](../docs/examples/python.zh-CN.md)。

## 安装

需要 Python 3.10 或更高版本。在 Windows x64 上打开 PowerShell，或在 Linux x86-64（glibc 2.28 及以上）上打开终端，运行下面的命令。[安装清单](wheels.txt)会为系统选择对应的安装包并核验文件哈希。

```sh
python -m pip install -r https://raw.githubusercontent.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/v0.3.1.9080/python/wheels.txt
```

Python 包 `mml-clustering` 采用独立版本号 **0.3.1b13**，无需安装 R。pip 会自动安装 NumPy、SciPy 和 pandas。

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

在刚才的终端输入 `python` 并按回车键。看到 `>>>` 后，就可以输入 Python 代码了。如果你的启动命令是 `python3`，安装时也请使用 `python3`。如果使用 Jupyter 笔记本，请选择安装了 MML 的 Python 环境，在代码单元中运行。

**请在同一次 Python 会话里，按顺序运行下面的代码。** 每段代码下方列出了预期输出，只复制代码即可。`print()` 的作用是把括号里的值显示出来。

```python
from mml_clustering import load_example, enumerate_louvain

# snn 是 SciPy 稀疏矩阵（scipy.sparse.csr_matrix），记录细胞间的连接强度。
# cells 是字符串列表（list），按矩阵行列的顺序列出细胞名。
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

第一行导入两个函数。**`load_example()` 只负责读取示例数据。** 等号左边的三个名字，依次接收这个函数返回的三样东西。

| 名字 | 里面是什么 |
| --- | --- |
| `snn` | 一张共享近邻图（SNN），用 SciPy 稀疏矩阵保存。每行和每列都代表一个细胞，交叉位置的数值表示两个细胞的连接强度。`(10, 10)` 表明行、列都对应这 10 个细胞。 |
| `cells` | 按矩阵顺序排列的细胞名。`cells[:3]` 只显示前三个名字。 |
| `k` | 建图时为每个细胞选取的近邻数，本例为 3。最终分成多少群要等算法运行后才知道。 |

## 2. 调用核心函数，搜索分群方案

```python
# fit 是本次搜索的结果对象（MMLResult），包含分群结果和计算设置。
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

第一个参数是图。其他参数通过名字指定。例如 `cell_names=cells` 中，等号左边是 MML 接收参数时用的名字，右边是你刚才读到的细胞名列表。`k=k` 的左右两边恰好同名。

`weights="jaccard"` 要求图上的权重符合这个近邻数对应的 Jaccard 相似度。`float("inf")` 表示无穷大。两个上限都这样设定，默认的 Simple Louvain 算法就会搜索所有非负分辨率，保留所有群数。

**`fit` 是我们给这次计算结果起的名字。** 它的类型是 `MMLResult`。名字后面加点号可以取出其中一部分。例如 `fit.scores` 是一张有行和列的表，Python 中用 pandas 的 DataFrame 来表示。`len(fit.scores)` 统计表的行数。这里的 12 表示这 10 个细胞有 **12 种不同的分群方案**。

| 想知道什么？ | 看哪里？ |
| --- | --- |
| 哪个方案的得分最高？ | `fit.scores` 是评分表，每行一个方案。 |
| 每个细胞分到了哪一群？ | `fit.partitions` 是细胞归属表，每行一个细胞，每个方案各占一列。 |
| 哪些分辨率会得到这个方案？ | `fit.intervals` 是区间表，每行一段分辨率。同一个方案可能出现在多段区间。 |
| 想得到一个最高分方案，可以选哪个分辨率？ | `fit.recommendation` 是推荐表，列出一个代表方案和对应的分辨率。 |
| 这次计算用了哪些设置？ | `fit.settings` 是用名字查找设置值的字典。试着运行 `print(fit.settings["k_used"])`。 |

## 3. 先看评分，再比较细胞归属

`.head()` 默认显示前五行。最左边从 0 开始的是行号。在不同表之间查找同一个方案时，请看 P1、P2 等方案编号。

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

`partition` 中的每个编号代表一整套分群方案。`n_clusters` 是方案里的群数。`modularity` 是经典模块度，`modularity_exact` 是它的精确分数形式。分数越高，意味着群内连接相对于模块度模型的预期越集中。

所有并列最高分的方案都会在 `is_max` 列标为 `True`。下面用它从**整张评分表**筛选出这些行，再读取 `partition` 列。

```python
# best 是一列方案编号（pandas.Series），保留所有并列最高分的方案。
best = fit.scores.loc[fit.scores["is_max"], "partition"]
print(best.tolist())
```

```text
['P5']
```

P5 的得分最高，为 0.409160。P4 和 P5 都有三群。我们选出这两列，看看前八个细胞。

```python
# fit.partitions 是细胞归属表（pandas.DataFrame），记录各方案中每个细胞的群号。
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

请看 **cell7**。在 P4 中，它和 cell8 同属第 3 群。到了 P5，它和 cell6 同属第 2 群。群数没变，细胞的归属却变了。

## 4. 查找能得到某个方案的分辨率

```python
# fit.intervals 是区间表（pandas.DataFrame），记录每段分辨率对应的分群方案。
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

看 P5 这一行。`lower` 和 `upper` 分别是区间的左、右端点。`True` 表示包含这个端点，`False` 表示不包含。P5 从 81/92 开始，到 243/136 之前结束。举例来说，分辨率取 1 就能得到 P5。

再找出 P8 这一行。Python 里的 `==` 用来判断两边是否相等。

```python
print(fit.intervals.loc[fit.intervals["partition"] == "P8"])
```

```text
  partition  lower  upper  lower_closed  upper_closed  n_clusters
7        P8  45/17  45/17          True          True           5
```

P8 的左右端点都是 45/17，且都包含在内。**这个方案只在一个分辨率出现。** 即使按 0.05 的步长一直扫到 3，也会漏掉它。

```python
# fit.recommendation 是单行推荐表（pandas.DataFrame），列出一个最高分方案和对应的分辨率。
# .item() 从选中的列取出唯一的值。
print(fit.recommendation["representative_partition"].item())
print(fit.recommendation["representative_resolution"].item())
```

```text
P5
81/92
```

本例中，最早能得到最高分方案的分辨率是 81/92。若第一个最高分区间不包含左端点，推荐表会给出区间内的代表值。如果要自己评分，可以逐列取出每个方案的标签，例如 `fit.partitions["P5"]`。[查看 498 个细胞在五种指标下的评分](../docs/hesc/methods.zh-CN.md)

## 5. 保存结果

第一行导入处理文件路径的工具。`Path.cwd()` 会显示保存 CSV 文件的文件夹。如果里面已有同名文件，请先换个文件名。`index=False` 省去额外的行号，`cell` 列仍然保留细胞名。

```python
from pathlib import Path

# Path.cwd() 返回路径对象（Path），指向将要保存文件的文件夹。
print(Path.cwd())
fit.partitions[["cell", "P5"]].to_csv("mml_p5.csv", index=False)
fit.scores.to_csv("mml_scores.csv", index=False)
fit.intervals.to_csv("mml_intervals.csv", index=False)
```

用表格软件打开 `mml_p5.csv` 就能看到每个细胞和它的群号。另外两个文件分别记录 12 种方案的得分和分辨率区间。

## 6. 减少计算时间

假设你只关心 0 到 1 的分辨率，且最多分成三群。下面把新结果命名为 `small`，原先的 `fit` 仍然可以查看。

```python
# small 是新的结果对象（MMLResult），只保留符合两个上限的方案。
small = enumerate_louvain(
    snn, cell_names=cells, k=k, weights="jaccard",
    r_max=1, max_clusters=3, workers=2,
)
print(len(small.scores))
```

```text
5
```

看到 `[0, 1]` 的提示，说明程序按指定范围搜索。共有五种分群符合要求。P8 的分辨率和群数都超出了这次设定的上限。

| 参数 | 怎样设置 |
| --- | --- |
| `r_max` | 搜索到这个分辨率，包含上限。默认上限为无穷大。可用 `"1/3"` 这类字符串输入精确分数。 |
| `max_clusters` | 每个方案最多可以有多少群，默认 101。调低上限可帮助 Simple 跳过部分计算。Python 的 Seurat 引擎按最终群数筛选结果。 |
| `workers` | 计算线程数。图较大时可尝试 2 或 4，设为 1 则使用单线程。 |

## 7. 使用 Seurat Louvain 或 Leiden

继续使用刚才那张图，把 `louvain_engine` 设为 `"seurat"`，再按 Seurat 5.5 的编号选择算法。无需预先指定分辨率，MML 会搜索所有非负分辨率。示例只有 10 个细胞，默认的 101 群上限足以覆盖所有群数。

### Louvain

算法 1 是 Louvain，改成 2 可以增加多层细化。先数一数 `scores` 有多少行，再筛出 `is_max` 为真的行，查看全部最高分方案。

```python
# louvain 是 Seurat Louvain 的结果对象（MMLResult），收录所有符合条件的分群方案。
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

MML 共找到 8 种分群，其中 P4 的经典模块度最高。用 `print(louvain.partitions["P4"])` 查看每个细胞的群号，用 `print(louvain.intervals)` 查看 P4 出现在哪些区间。

### Leiden

把算法编号换成 4。

```python
# leiden 是同一张图的 Leiden 结果对象（MMLResult），收录符合条件的分群方案。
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

Leiden 找到 7 种方案，其中有两种并列最高。运行 `print(leiden.partitions[["P4", "P5"]])` 就能对照两列群号。每次运行都会单独为方案编号，跨算法比较时要看细胞归属。`raw` 保存归并单细胞群之前的结果。

<details>
<summary>进阶选读 · 以前用的分辨率对应哪个方案？</summary>

假如你以前在 Seurat 里用的是 0.8，MML 默认会附带一次对 0.8 的查询。运行 `print(louvain.queries)` 就能看到，0.8（即 4/5）对应 P3。这次枚举还找到了模块度更高的 P4。用 `print(louvain.query_idents.head())` 可以查看查询位置上前几个细胞的群号。

要查询其他位置，可以在 `seurat_control` 中加入 `"resolution": ["1/2", "4/5"]`。用 `"resolution": None` 可以关闭附加查询。查询设置不会改变枚举结果。要限制搜索范围，请设置 `r_max`。

</details>

<details>
<summary>如何对齐 Seurat 的设置</summary>

- **Louvain** · 对齐图、细胞顺序、随机种子 `random_seed`、启动次数 `n_start`、迭代上限 `n_iter`、单例归并设置 `group_singletons` 和模块度函数 `modularity_fxn`。第二种模块度函数的分辨率范围为 [0, 1]。也可使用 `n.start` 这类带点的参数名。
- **Leiden** · MML 对应 Seurat 的 `leidenbase` 模块度路径（RBConfiguration）。每个正值矩阵项对应一条有向单位边。另行报告的经典模块度使用去掉自环的加权图。小于 1 的种子按 1 处理。可按细胞顺序传入初始群编号 `initial_membership`（从 1 开始）和节点大小 `node_sizes`。此模式不支持 igraph 后端或 CPM 目标。

MML 使用精确算术。接近平局时，Seurat 的浮点计算可能给出不同的结果。

</details>

## 8. 换用自己的图或 AnnData 文件

**SciPy 或 NumPy。** 把第 2 步中的 `snn` 换成自己的细胞连接图。基因表达矩阵的行列含义不同，不能直接传入这里。可使用非空、对称的稀疏矩阵或二维数组，权重必须是有限的非负数。行和列按相同的细胞顺序排列，每个细胞的名字都要唯一。改变细胞顺序可能改变结果。`k` 请填写建图时实际使用的近邻数。

**AnnData（可选）。** 再打开一个使用相同 Python 环境的终端，运行 `python -m pip install anndata`。回到原来的 Python 会话中，先用前面 10 个细胞的图练习。

```python
import anndata as ad
import pandas as pd

# adata 是单细胞数据对象（anndata.AnnData），把细胞信息和图保存在一起。
# adata.obs 是细胞信息表（pandas.DataFrame），每行对应一个细胞。
adata = ad.AnnData(obs=pd.DataFrame(index=cells))
# adata.obsp 是按名称存取细胞间矩阵的映射，这里给图取名 RNA_snn。
adata.obsp["RNA_snn"] = snn
print(list(adata.obsp))
```

```text
['RNA_snn']
```

换用真实数据时，把上面以 `adata` 开头的两行替换为 `adata = ad.read_h5ad("cells.h5ad")`。`list(adata.obsp)` 会列出可用的细胞间关系矩阵。把下面的 `graph` 改为实际使用的 SNN 图名，`k` 改为建图时的近邻数。Scanpy 的 `connectivities` 可能采用不同的建图方法。如果权重并非 Jaccard 相似度，请查看下方的权重选项。

```python
# result 是结果对象（MMLResult），保存对 adata 中这张图的搜索结果。
result = enumerate_louvain(adata, graph="RNA_snn", k=k, weights="jaccard")
# adata.uns["mml"] 将保存一个字典（dict），包含结果表和设置。
result.store(adata)
# winners 是一列方案编号（pandas.Series），列出这张图的全部最高分方案。
winners = result.scores.loc[result.scores["is_max"], "partition"]
print(winners.tolist())
```

```text
['P5']
```

AnnData 通过 `adata.obs_names` 自动提供细胞名。`result.store(adata)` 将结果表、设置和适用时的转换图存入 `adata.uns["mml"]`。请先完成这一步，再调整细胞顺序或筛选细胞。

本例只有一个最高分方案 P5。分析自己的数据时，请从打印的列表里选一个方案名。如果有多个方案并列，可以先比较细胞归属。如果列表为空，先检查输入图和搜索上限。

```python
# chosen 是字符串（str），指定要保存标签的方案编号。
chosen = "P5"
# labels 是按细胞名索引的一列群号（pandas.Series），来自选中的方案。
labels = result.partitions.set_index("cell")[chosen]
# adata.obs_names 是细胞名索引（pandas.Index），用来对齐新列和原有细胞的顺序。
# 新列 mml_group 是分类序列（pandas.Series），群号代表类别。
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

`set_index("cell")` 用细胞名查找群号。`reindex(adata.obs_names)` 让标签按对象中的细胞顺序排列。最后一个数字是缺失标签的个数。如果大于 0，请先核对细胞名再保存。

给新文件取一个尚未使用的名字，就能保留原文件。

```python
adata.write_h5ad("cells_with_mml.h5ad")
```

重新打开文件后，运行 `import json` 和 `json.loads(adata.uns["mml"]["settings_json"])` 即可查看设置。

<details>
<summary>选择图的权重</summary>

- `weights="auto"` 将非对角正边权重映射到有界 Jaccard 表。若将自动模式的结果命名为 `auto_fit`，可用 `auto_fit.settings["auto_weights"]` 检查选表方式和误差，用 `auto_fit.auto_graph` 查看转换后的图。
- `weights="jaccard"` 要求权重严格符合指定 `k` 对应的 Jaccard 表。
- `weights="stored"` 按原样使用存储的双精度权重，此时省略 `k`。

</details>

<details>
<summary>并行计算与计时</summary>

Simple 默认用 `split_points="auto"` 选择起始区间。也可传入一组手动指定的分割点，或用 `None` 从一个区间开始。Seurat 默认使用搜索范围内的 0.5、1 和 2 作为分割点。

启用多个线程、图至少有 128 个细胞、需要搜索的连通部分至少有 1,024 条边时，Simple 抽取至多 4,096 条正权边，按范围内单例阈值的分位数划分至多 16 个起始区间。阈值重复时区间会减少。单线程、小图或总整数权重达到 256 位时，从一个区间启动。各线程可接手未完成的分支，沿用细胞归属、下一次访问的位置和精确区间端点。

```python
# plan 是字典（dict），记录 Simple 怎样在线程之间分配搜索任务。
plan = fit.settings["search_plan"]
print(plan["initial_plan"]["split_points"])
print(plan["scheduler"]["branch_jobs"])
print(plan["scheduler"]["worker_busy_seconds"])
```

`root_threshold_stays` 和 `root_multicell_stays` 分别记录单细胞群和多细胞群中，Simple 证明细胞在整段区间都会留群的访问次数。线程工作时间包含评分。整体用时还包括图转换、程序启动和整理结果表。C++ 程序在本机运行，通过独立的临时目录交换数组。

</details>

<details>
<summary>用 R 参考结果检查安装</summary>

```python
from mml_clustering import verify_example

# ten 和 hesc 都是结果对象（MMLResult），分别保存两个内置数据集的核验结果。
ten = verify_example("ten_cells")
hesc = verify_example("hesc")
print(len(hesc.scores), len(hesc.intervals))
```

两项检查都覆盖全部群数，逐项核对细胞归属、区间端点、评分和推荐结果。498 个细胞的示例有 975 种分群、992 段区间。采用默认的 101 群上限时保留 303 种分群。[验证记录](validation/README.md) · [Simple 完备性与多项式上界的 Lean 证明](../proofs/README.md)

</details>

王俊博、李国斌和廖建友共同开发了 MML。[GPL-3.0 许可证](COPYING)

# MML Python 使用指南

[English](README.md) · **简体中文** · [MML 首页](../README.zh-CN.md)

调节分辨率时，哪些细胞会换群？固定一张共享近邻图（SNN）后，MML 可以列出指定算法在搜索范围和群数限制内能得到的所有分群方案。

## 安装

需要 Python 3.10 或更高版本。在 Windows x64 或 Linux x86-64（glibc 2.28 及以上）的终端中运行以下命令。[安装清单](wheels.txt)会为系统选择对应的安装包并核验文件哈希。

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

## 哪些细胞换了群？

按顺序运行下面的示例。包里自带一张 SciPy 稀疏矩阵形式的图、细胞名和建图时使用的近邻数 `k`。

```python
from mml_clustering import load_example, enumerate_louvain

snn, cells, k = load_example("ten_cells")
fit = enumerate_louvain(snn, cell_names=cells, k=k, max_clusters=float("inf"))

print(fit.partitions[["cell", "P4", "P5"]])
print(fit.scores.loc[fit.scores["is_max"]])
print(fit.intervals.query("partition in ['P4', 'P5', 'P8']"))
```

Simple Louvain 找到 **12 种分群**。请看 `cell7` 这一行。在 P4 中，它和 `cell8` 同群。在 P5 中，它和 `cell6` 同群。两个方案都是三群，P5 的经典模块度最高（0.40916）。

| 分群方案 | 产生该方案的分辨率 |
| --- | --- |
| P4 | `729/938 ≤ r < 81/92` |
| P5 | `81/92 ≤ r < 243/136` |
| P8 | 仅 `r = 45/17` |

P8 的两个端点相同，且都包含在区间内。即使按 0.05 的步长一直扫到 3，仍会漏掉这个五群方案。

要用自己的指标评分，可跳过 `fit.partitions` 的 `cell` 列，逐列取出分群标签。`fit.scores` 给出经典模块度的小数和精确分数，并标出所有并列最高分。`fit.recommendation` 给出最早取得最高分的分辨率。若第一个最高分区间不含左端点，则另给一个区间内的代表值。

## 怎样减少计算量

```python
small = enumerate_louvain(snn, cell_names=cells, k=k, weights="jaccard",
                          r_max=1, max_clusters=3, workers=2)
print(small.intervals)
```

这次会得到五种分群。看到关于 `[0, 1]` 的提示，说明已按指定范围搜索。

| 参数 | 选择方法 |
| --- | --- |
| `r_max` | 从 0 搜到指定上限，包含端点。默认上限为正无穷。可用 `"1/3"` 这类字符串传入精确分数。 |
| `max_clusters` | 保留群数不超过上限的方案，默认上限为 101。较低的上限可帮助 Simple 跳过部分计算。Python 的 Seurat 引擎按最终群数筛选输出。 |
| `workers` | 图较大时可以试用 2 或 4 个线程。设置为 1 可单线程运行。 |

两个上限都设置为 `float("inf")`，即可在算法支持的全部非负分辨率上保留所有群数。

## 使用 Seurat Louvain 或 Leiden

算法编号和 Seurat 5.5 的 `FindClusters()` 一致。`1` 是 Louvain，`2` 是带多层细化的 Louvain，`4` 是 Leiden。`resolution` 用于查询指定位置的结果，`r_max` 决定搜索上限。

```python
def cluster_at(algorithm):
    return enumerate_louvain(
        snn, cell_names=cells, k=k, weights="jaccard",
        louvain_engine="seurat", max_clusters=float("inf"),
        seurat_control={"algorithm": algorithm, "resolution": 0.8,
                        "random_seed": 0, "n_iter": 10},
    )

louvain = cluster_at(1)
refined = cluster_at(2)
leiden = cluster_at(4)
print(louvain.queries)
print(leiden.query_idents)
```

`queries` 给出每个查询位置对应的方案。`query_idents` 给出每个细胞的标签。`raw` 保留单例处理前的结果。一次查询多个位置可用 `"resolution": ["1/2", "4/5"]`。P3 等方案编号仅对当次运行有效，跨次比较时请核对细胞归属。

<details>
<summary>如何对齐 Seurat 的设置</summary>

- **Louvain** · 对齐图、细胞顺序、随机种子 `random_seed`、启动次数 `n_start`、迭代上限 `n_iter`、单例归并设置 `group_singletons` 和模块度函数 `modularity_fxn`。第二种模块度函数的分辨率范围为 [0, 1]。也可使用 `n.start` 这类带点的参数名。
- **Leiden** · MML 对应 Seurat 的 `leidenbase` 模块度路径（RBConfiguration）。每个正值矩阵项对应一条有向单位边。另行报告的经典模块度使用去掉自环的加权图。小于 1 的种子按 1 处理。可按细胞顺序传入初始群编号 `initial_membership`（从 1 开始）和节点大小 `node_sizes`。此模式不支持 igraph 后端或 CPM 目标。

MML 使用精确算术。接近平局时，Seurat 的浮点计算可能给出不同的结果。

</details>

## 换用自己的图，保存分群标签

**SciPy**　把 `snn` 换成非负、对称的稀疏矩阵或二维数组。行列采用相同的细胞顺序，细胞名要唯一，`k` 填建图时实际使用的近邻数。改变细胞顺序可能改变结果。

**AnnData**　先在终端运行 `python -m pip install anndata`。可以继续用前面的十个细胞练习。

```python
import anndata as ad
import pandas as pd

adata = ad.AnnData(obs=pd.DataFrame(index=cells))
adata.obsp["RNA_snn"] = snn
```

使用自己的数据时，将上面以 `adata` 开头的两行替换为 `adata = ad.read_h5ad("cells.h5ad")`。运行 `list(adata.obsp)` 查找 SNN 图名，再替换下方的 `graph` 和 `k`。Scanpy 的 `connectivities` 可能采用不同的建图方法。

```python
result = enumerate_louvain(adata, graph="RNA_snn", k=k)
result.store(adata)
best = result.scores.loc[result.scores["is_max"], "partition"]
print(best.tolist())
```

本例只有一个最高分方案 P5。下面把它的标签存入 `adata.obs`。若有多个方案并列，先比较它们，再将第一行改成你的选择，例如 `chosen = "P5"`。若 `best` 为空，保存前请先检查上限设置和输入图。

```python
chosen = best.item()
adata.obs["mml_group"] = result.partitions[chosen].astype("category")
adata.write_h5ad("cells_with_mml.h5ad")
```

`result.store(adata)` 将结果表、设置以及适用时的转换图存入 `adata.uns["mml"]`。重新打开文件后，运行 `import json` 和 `json.loads(adata.uns["mml"]["settings_json"])` 即可检查设置。

<details>
<summary>选择图的权重</summary>

- `weights="auto"` 将非对角正边权重映射到有界 Jaccard 表。可用 `result.settings["auto_weights"]` 检查选表方式和误差，用 `result.auto_graph` 查看转换后的图。
- `weights="jaccard"` 要求权重严格符合指定 `k` 对应的 Jaccard 表。
- `weights="stored"` 按原样使用存储的双精度权重，此时省略 `k`。

</details>

<details>
<summary>并行计算与计时</summary>

Simple 默认用 `split_points="auto"` 选择起始区间。也可传入一组手动指定的分割点，或用 `None` 从一个区间开始。Seurat 默认使用搜索范围内的 0.5、1 和 2 作为分割点。

启用多个线程、图至少有 128 个细胞、需要搜索的连通部分至少有 1,024 条边时，Simple 抽取至多 4,096 条正权边，按范围内单例阈值的分位数划分至多 16 个起始区间。阈值重复时区间会减少。单线程、小图或总整数权重达到 256 位时，从一个区间启动。各线程可接手未完成的分支，沿用细胞归属、下一次访问的位置和精确区间端点。

```python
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

ten = verify_example("ten_cells")
hesc = verify_example("hesc")
print(len(hesc.scores), len(hesc.intervals))
```

两项检查都覆盖全部群数，逐项核对细胞归属、区间端点、评分和推荐结果。498 个细胞的示例有 975 种分群、992 段区间。采用默认的 101 群上限时保留 303 种分群。[验证记录](validation/README.md) · [Simple 完备性与多项式上界的 Lean 证明](../proofs/README.md)

</details>

王俊博、李国斌和廖建友共同开发了 MML。[GPL-3.0 许可证](COPYING)

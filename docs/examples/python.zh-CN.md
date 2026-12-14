# 用 Python 和 Scanpy 给 498 个细胞分群

[English](python.md) · [MML 首页](../../README.zh-CN.md) · [同一示例的 R 版](r.zh-CN.md) · [完整脚本](first-run.py)

把这 498 个细胞分成 8 群或 9 群，差别在哪里？你会从一张已建好的共享近邻图（SNN）出发，用 MML 列出分群方案，按模块度选出一套，再画图比较。

[看图](#plot) · [用几何指标挑选](#geometry) · [缩短计算时间](#limits) · [Seurat Louvain 和 Leiden](#seurat) · [换成自己的数据](#own)

## 先安装 Python 包，只需一次

如果你使用 Windows x64 或 Linux x86-64（glibc 2.28 及以上），请准备 Python 3.10 或更新版本。在**终端**里运行下面的命令，Windows 可以用 PowerShell。它会安装独立运行的 Python 包 `mml-clustering` 0.3.1b13，无需安装 R。[其他安装方式](../../python/README.zh-CN.md)

```sh
python -m pip install -r https://raw.githubusercontent.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/v0.3.1.9080/python/wheels.txt
python -m pip install scanpy scikit-learn
```

接下来打开 Python 笔记本，或在终端输入 `python`。在同一个窗口依次运行代码块。`print()` 会显示结果，代码下方给出了可供对照的输出。

## 1. 读入示例，看看图在哪里

[教学文件](../hesc/README.md)已经准备好分群用的图、评分用的 10 个主成分以及画图用的 UMAP 坐标。首次运行会把 `mml-hesc-9b553c2.h5ad` 下载到当前文件夹。以后会复用这份文件，每次读入前都会[核对校验值](../hesc/README.md#checksums)。

```python
from hashlib import sha256
from pathlib import Path
from urllib.request import urlretrieve

import scanpy as sc
import matplotlib.pyplot as plt
from mml_clustering import enumerate_louvain

# url 是字符串，保存下载地址。
url = "https://raw.githubusercontent.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/9b553c25c2057c2d5b9ffee9b991c1ead2575253/docs/hesc/hesc.h5ad"
# path 是 Path 对象，指定这个版本的教学文件保存在何处。
path = Path("mml-hesc-9b553c2.h5ad")
if not path.exists():
    urlretrieve(url, path)
# expected 是这份教学文件的 SHA-256 校验值（字符串），读入前先核对。
expected = "b0ff80fbf54fa72fe4878a9a22a51c1d8d46946cd0282e14fa0cbc5ed36e324d"
if sha256(path.read_bytes()).hexdigest() != expected:
    raise ValueError("File mismatch. Run this example in an empty folder.")

# adata 是 AnnData 对象，里面有细胞、邻接图和坐标。
adata = sc.read_h5ad(path)
print(list(adata.obsp))
print(adata.obsp["RNA_snn"].shape)
```

```text
['RNA_snn']
(498, 498)
```

图名是 `RNA_snn`。它的 498 行和 498 列对应同一批细胞。每个数值反映两个细胞通过共同近邻联系得有多紧密。

## 2. 用 `enumerate_louvain()` 列出分群方案

把 AnnData 对象 `adata` 和图名交给 MML。建这张图时，每个细胞取了 `k = 20` 个近邻。`weights = "jaccard"` 会按这个近邻数核对边的权重。把两个上限都设为无穷大，就能用 Simple Louvain 搜索所有非负分辨率，保留所有群数。

```python
# fit 是 MMLResult 对象，包含四个 pandas 数据框和一个记录参数的字典。
fit = enumerate_louvain(
    adata, graph="RNA_snn", k=20, weights="jaccard",
    r_max=float("inf"), max_clusters=float("inf"),
)
print(type(fit).__name__)
# scores 数据框每行是一种方案，intervals 数据框每行是一段分辨率区间。
print(len(fit.scores))
print(len(fit.intervals))
```

```text
MMLResult
975
992
```

`enumerate_louvain()` 直接返回一个 **MMLResult 对象**。我们把它命名为 `fit`，用点号取出其中的一项。这里共得到 **975 种分群方案和 992 个区间**。同一种方案可以出现在多个区间里。

| 取出哪一项 | 类型 | 可以看什么 |
| --- | --- | --- |
| `fit.scores` | pandas 数据框 | 每种方案一行，查看群数和得分 |
| `fit.partitions` | pandas 数据框 | 每个细胞一行，每种方案一列群号 |
| `fit.intervals` | pandas 数据框 | 哪些分辨率会得到这个方案 |
| `fit.recommendation` | pandas 数据框 | 一个最高分方案及能得到它的分辨率 |
| `fit.settings` | 字典 | 图名、近邻数等运行参数 |

## 3. 从评分表里挑一个方案

用 `head(6)` 看前六行。`partition` 是方案编号，`n_clusters` 才是这个方案分成了几群。

```python
# scores 是从 fit.scores 取出四列组成的 pandas 数据框。
scores = fit.scores[["partition", "n_clusters", "modularity", "is_max"]]
print(scores.head(6))
```

```text
  partition  n_clusters  modularity  is_max
0        P1           3    0.361003   False
1        P2           4    0.668051   False
2        P3           5    0.734771   False
3        P4           6    0.810884   False
4        P5           7    0.842510   False
5        P6           8    0.863349    True
```

**P6 是第六种方案，把细胞分成了八群。** 末列的 `True` 表示它的经典模块度在 975 种方案中最高。换成自己的数据时，最高分可能排在后面。用 `scores[scores["is_max"]]` 能看到所有最高分方案，包括并列的情况。

```python
# chosen 是字符串，保存选中的方案编号。
chosen = "P6"
# fit.partitions 是数据框。每行是一个细胞，每个以 P 开头的列是一种方案。
print(fit.partitions[[chosen]].head())
```

```text
                         P6
D2_25somitomere.p9c5r3    1
H7hESC.p7c8r3             2
D2_25somitomere.p9c10r6   3
Sclerotome.p2c2r2         4
DLL1PXM.p8c11r8           1
```

左边是细胞名，右边是 P6 里的群号。前两个细胞分别属于第 1 群和第 2 群。现在就能用这些群号画图。要查看 P6 对应的精确分辨率区间，可以运行 `print(fit.intervals[fit.intervals["partition"] == chosen])`。

<a id="plot"></a>

## 4. 用 `sc.pl.umap()` 画出选中的分群

按 `chosen` 取出那一列群号。用细胞名匹配，即使行的顺序变了，群号也能写回对应的细胞。新列取名 `mml_group`。下面的输出依次给出第 1 到第 8 群的细胞数。

```python
# labels 是按细胞名索引的 pandas Series，每个细胞对应一个群号。
labels = fit.partitions.set_index("cell")[chosen]
# adata.obs 是细胞信息数据框。新列 mml_group 是按细胞名对齐的分类 Series。
adata.obs["mml_group"] = labels.reindex(adata.obs_names).astype("category")
print(adata.obs["mml_group"].value_counts().sort_index().tolist())

# colors 是列表，给示例中第 1 到第 9 群依次配色。
colors = ["#33A02C", "#6A3D9A", "#A6CEE3", "#E31A1C", "#B2DF8A",
          "#FB9A99", "#1F78B4", "#B15928", "#FF7F00"]
if labels.nunique() > len(colors):
    colors = None
# ax 是 Matplotlib 的 Axes 对象，表示画出这张图的坐标区。
ax = sc.pl.umap(adata, color="mml_group", palette=colors, size=14,
                title=chosen, show=False)
plt.show()
```

```text
[68, 51, 75, 62, 68, 55, 83, 36]
```

想画右图，把第 3 步最后一段的 `chosen` 改成 `"P8"`，只需重跑那段和第 4 步。图和 UMAP 坐标都沿用原来的。P8 与[九类参考标签](../hesc/methods.zh-CN.md)最吻合。

| P6 · 8 群 | P8 · 9 群 |
| --- | --- |
| ![P6 的第 7 群有 83 个蓝色细胞](../hesc/scanpy-p6.png) | ![P8 把其中 20 个细胞分入橙色的第 9 群](../hesc/scanpy-p8.png) |

**UMAP 图**中每个点代表一个细胞，横纵轴是两个 UMAP 坐标，颜色代表群号。看左上角，P6 的第 7 群有 83 个细胞。换成 P8 后，63 个仍为蓝色，20 个变成橙色的第 9 群。其余各群的成员都没变。 [复现图中排版](../hesc/plot.py)

<a id="geometry"></a>

## 5. 用 scikit-learn 按自己选的几何指标挑分群

各群分得开吗？把**同一组细胞坐标**和**每个方案的一列群号**交给 [scikit-learn](https://scikit-learn.org/stable/modules/clustering.html#clustering-performance-evaluation) 打分。分群已经由 MML 算好。这里用建图时的 10 个主成分衡量距离，UMAP 只用于展示。

### 先决定比较哪些方案

假设你预计最多有 12 群，这次就比较 2 到 12 群的方案。换数据时请根据研究问题调整范围。这组指标要求至少有两群，且群数小于细胞数。

```python
import numpy as np
import pandas as pd
from sklearn import metrics

# X 是 NumPy 数组，按 AnnData 的细胞顺序排列，每个细胞有 10 个主成分坐标。
X = adata.obsm["X_pca"][:, :10]
# memberships 是分群数据框，按同样的细胞顺序排列。
memberships = fit.partitions.set_index("cell").loc[adata.obs_names]
# candidates 是数据框，只保留你想比较的分群方案。
candidates = scores[scores["n_clusters"].between(2, 12)]
print(len(candidates))
if candidates.empty:
    raise ValueError("No candidates in this cluster range")
```

```text
27
```

975 种方案中有 **27 种**符合条件。这里筛选能省下评分时间。要缩短枚举时间，可以在[运行 MML 前设上限](#limits)。

### 每个方案只打一次分

| `metric` 怎么填 | 指标看什么 | 怎么选 |
| --- | --- | --- |
| `"CH"` · Calinski–Harabasz | 群间差异相对群内差异有多大 | 取最大 |
| `"DB"` · Davies–Bouldin | 各群是否紧凑，和最容易混淆的群是否分得开 | 取最小 |
| `"silhouette"` · 平均轮廓系数 | 细胞是否更接近自己所在的群 | 取最大 |

三个 scikit-learn 函数都接收坐标和群号。循环会把方案编号和分数放在同一行，方便之后取回群号。

```python
# rows 是列表。循环每次为一种候选方案添加一个字典。
rows = []
for pid in candidates["partition"]:
    # pid 是 "P6" 这样的字符串。groups 是存放这套群号的 pandas Series。
    groups = memberships[pid]
    rows.append({
        "partition": pid,
        "CH": metrics.calinski_harabasz_score(X, groups),
        "DB": metrics.davies_bouldin_score(X, groups),
        "silhouette": metrics.silhouette_score(X, groups),
    })

# geometry 是数据框，每行是一个候选方案，每个指标占一列。
geometry = pd.DataFrame(rows)
print(geometry.head(6))
```

```text
  partition          CH        DB  silhouette
0        P1   67.422768  1.132114    0.210090
1        P2   86.408338  1.499900    0.299034
2        P3   87.315806  1.339873    0.294874
3        P4  120.436507  1.115891    0.409403
4        P5  147.716103  0.915944    0.467489
5        P6  172.760004  0.809900    0.521489
```

### 改一行，选择你想用的指标

先用 `"CH"`。想换指标，只要改下面的 `metric`，重跑这一段。代码用未四舍五入的分数比较。

```python
# metric 是字符串，可填 "CH"、"DB" 或 "silhouette"。
metric = "CH"
# valid 是数据框，只保留所选指标得分为有限数值的方案。
valid = geometry[np.isfinite(geometry[metric])]
if valid.empty:
    raise ValueError("No finite scores for this metric")
# best 是数值。这三个指标中，只有 DB 取最小值。
best = valid[metric].min() if metric == "DB" else valid[metric].max()
# winners 是数据框，保留全部并列最优的方案。
winners = valid[valid[metric] == best]
print(winners["partition"].tolist())
# 只有一个最优方案时，用它的编号作图。
if len(winners) == 1:
    chosen = winners["partition"].iloc[0]
```

```text
['P6']
```

CH 选出 **P6**。此时 `chosen` 已更新，直接重跑[第 4 步](#plot)即可画图。如果并列，请把 `chosen` 依次设为各个胜出方案的编号，分别画图。

**如果你预计恰好有九群呢？** 把 `.between(2, 12)` 改成 `.eq(9)`，重跑第 5 步。符合条件的有六种方案，CH 选 P11，DB 选 P7。可以进一步检查分群有分歧的细胞及其标志基因。

**为什么要先定范围？** 如果比较 2 到 497 群的全部 974 种方案，DB 最低的是 P974。它分了 497 群，其中 496 群只有一个细胞。仅凭 DB 低，还不能确定这些群是否对应有意义的细胞类型。

<a id="limits"></a>

## 6. 缩短计算时间

分辨率只搜索到 1，保留最多八群的方案，使用至多两个工作线程。运行时会提示搜索范围是 [0, 1]。

```python
# small 是 MMLResult 对象，保存限制范围后的结果。
small = enumerate_louvain(
    adata, graph="RNA_snn", k=20, weights="jaccard",
    r_max=1, max_clusters=8, workers=2,
)
print(len(small.scores))
```

```text
6
```

剩下六种方案，P6 仍在其中。P8 需要更高的分辨率和九个群，因此会被排除。减小 `r_max` 能缩小搜索范围。降低 `max_clusters` 也能让 Simple Louvain 跳过部分计算。默认上限是 101 群。部分 Seurat 模式会先搜索，再按群数筛选。

<a id="seurat"></a>

## 7. 使用 Seurat Louvain 或 Leiden

按 Seurat 5.5 的编号选择算法。**无需填写 `resolution`。** 为了让示例快些跑完，`r_max = 1` 将搜索范围限定在从 0 到 1 的整个区间。去掉 `r_max` 就会在当前设置下搜索所有非负分辨率。将 `max_clusters` 设为 `float("inf")` 就能放开默认群数上限。

### Louvain

算法 1 是 Louvain。要用带多层细化的 Louvain，把编号改为 2。

```python
# lou 是 MMLResult 对象。seurat_control 是指定算法设置的字典。
lou = enumerate_louvain(
    adata, graph="RNA_snn", k=20, weights="jaccard",
    r_max=1, workers=2, louvain_engine="seurat",
    seurat_control={"algorithm": 1},
)
print(len(lou.scores))
print(lou.scores.loc[lou.scores["is_max"], ["partition", "n_clusters", "modularity"]])
```

```text
6
  partition  n_clusters  modularity
5        P6           8    0.863349
```

### Leiden

图和搜索范围保持不变，把算法编号改成 4。

```python
# lei 是 MMLResult 对象。seurat_control 是指定算法设置的字典。
lei = enumerate_louvain(
    adata, graph="RNA_snn", k=20, weights="jaccard",
    r_max=1, workers=2, louvain_engine="seurat",
    seurat_control={"algorithm": 4},
)
print(len(lei.scores))
print(lei.scores.loc[lei.scores["is_max"], ["partition", "n_clusters", "modularity"]])
```

```text
7
  partition  n_clusters  modularity
6        P7           8    0.863349
```

Louvain 得到六种方案，Leiden 得到七种。模块度最高的分别是 P6 和 P7。每次运行都会重新编号。想看 Leiden 的最高分方案，设 `fit = lei` 和 `chosen = "P7"`，再运行[第 4 步](#plot)。

<details>
<summary>和 Seurat 比较时要对齐哪些设置？</summary>

- **Louvain** · 对齐 SNN 图、细胞顺序、随机种子、启动次数、迭代上限和单例归并设置。默认模块度设置覆盖所有非负分辨率，Seurat 的第二种模块度设置只搜索 [0, 1]。
- **Leiden** · 算法 4 对应 Seurat 5.5 的 `leidenbase` 模块度路径（RBConfiguration）。优化时，每个正值矩阵项对应一条有向单位边。另行报告的经典模块度使用去掉自环的加权图。该模式不支持 igraph 后端或 CPM 目标。

MML 使用精确算术。接近平局时，Seurat 的浮点计算可能选中不同的群。每次运行都会单独编号，比较结果时请看细胞归属。

</details>

<a id="own"></a>

## 换成自己的数据

把 `adata` 换成自己的 AnnData 对象。在 `adata.obsp` 中找到 Jaccard SNN 图，并填入建图用的近邻数。Scanpy 的 `connectivities` 可能采用不同的权重。画图需要 `adata.obsm["X_umap"]`。评分时选取实际用于建图的主成分。若群数改变，可去掉 `palette=colors`，让 Scanpy 自动配色。

[准备自己的图](../../python/README.zh-CN.md#8-换用自己的图或-anndata-文件) · [免下载的 10 细胞练习](../../python/README.zh-CN.md) · [教学数据说明](../hesc/README.md)

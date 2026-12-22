# 用 Python 和 Scanpy 给 498 个细胞分群

[English](python.md) · [MML 首页](../../README.zh-CN.md) · [同一示例的 R 版](r.zh-CN.md) · [完整脚本](first-run.py)

给这 498 个细胞分群时，模块度最高的方案把它们分成了 8 群。可要说哪种分法最接近原研究的细胞分类，答案却是 9 群。多出来的那一群，原来和哪些细胞在一起？我们先用 MML 找出各种分法，再把这两种结果画出来比较。

[安装](#install) · [运行脚本](#run) · [画图](#plot) · [换个指标](#geometry) · [减少计算量](#limits) · [Seurat Louvain 和 Leiden](#seurat) · [换成自己的数据](#own)

<a id="先安装-python-包只需一次"></a>
<a id="install"></a>

## 安装 Python 版 MML

需要 Python 3.10 或更高版本，支持 Windows x64 和 Linux x86-64（glibc 2.28 及以上），无需安装 R。完整示例已在 Windows 11 x64 上测试，使用 CPython 3.12.7、mml-clustering 0.3.1b13、Scanpy 1.12.6 和 scikit-learn 1.10.0。

在空文件夹里打开终端。建议先运行 `python -m venv .venv` 创建独立环境。Linux 上如果用 `python3` 启动 Python，请用 `python3 -m venv .venv`。在 PowerShell 里输入 `.\.venv\Scripts\Activate.ps1` 激活，用 Bash 时输入 `source .venv/bin/activate`。如果 PowerShell 禁止运行激活脚本，可以把后面命令里的 `python` 换成 `.\.venv\Scripts\python.exe`。

**只想运行[主页的内置核验](https://bioinfocentersysmh.github.io/Modularity-Max-Cluster-Under-Louvain/index.zh-CN.html#code)**，下面这条命令就能装好 MML 及其运行依赖。`v0.3.1.9080` 指定安装清单的版本，Python 包本身的版本号是 `0.3.1b13`。[其他安装方式](../../python/README.zh-CN.md)

```sh
python -m pip install -r https://raw.githubusercontent.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/v0.3.1.9080/python/wheels.txt
```

**要跟着教程画图和评分**，还需要在同一环境里安装 Scanpy 和 scikit-learn。

```sh
python -m pip install scanpy scikit-learn
```

<a id="run"></a>

## 运行完整示例

请先按[安装步骤](#install)装好 MML、Scanpy 和 scikit-learn。打开 [first-run.py](first-run.py)，用 GitHub 的 **Download raw file** 按钮把脚本保存到安装时准备的文件夹或新的空文件夹。如需试用 R 版，请另建文件夹。在脚本所在的目录打开终端，用装好 MML 的 Python 环境运行以下命令。

```sh
python first-run.py
```

首次运行需要能访问 GitHub。预期得到 **975 种分群、992 个区间**和两张图（`mml-P6.png`、`mml-P8.png`），并看到 **20 个细胞**从第 7 群转入第 9 群。脚本把图片保存到当前文件夹后，会继续评分并运行其他算法。已有的同名图片会保留。需要重新出图时，请换一个新文件夹。

**如果想逐步运行**，可以选择同一 Python 环境的 Jupyter 内核，也可以在终端输入 `python`。在同一个会话里按顺序运行下文代码。使用 `>>>` 交互终端时，请保留缩进代码块后的空行。如果仍看到 `...`，在空行按一次回车。每段代码后的输出供核对。

<a id="1-读入示例看看图在哪里"></a>

## 1. 读入数据，找到分群用的 SNN 图

这次不用从头建图。[示例文件](../hesc/README.md)里已经有了分群用的共享近邻图（SNN）、后面打分要用的 10 个主成分，以及画图用的 UMAP 坐标。第一次运行时，代码会把 `mml-hesc-9b553c2.h5ad` 下载到当前文件夹。以后再运行，就直接用这份文件。每次读入前，代码都会自动[核对校验值](../hesc/README.md#checksums)。

```python
from hashlib import sha256
from pathlib import Path
from urllib.request import urlretrieve

import scanpy as sc
import matplotlib.pyplot as plt
from mml_clustering import enumerate_louvain

# url 是字符串，保存下载地址。
url = "https://raw.githubusercontent.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/9b553c25c2057c2d5b9ffee9b991c1ead2575253/docs/hesc/hesc.h5ad"
# path 是 Path 对象，指定示例文件在本地的保存位置。
path = Path("mml-hesc-9b553c2.h5ad")
if not path.exists():
    _ = urlretrieve(url, path)

# expected 是字符串，存着原文件的 SHA-256 校验值。用它检查下载的文件是否完整。
expected = "b0ff80fbf54fa72fe4878a9a22a51c1d8d46946cd0282e14fa0cbc5ed36e324d"
if sha256(path.read_bytes()).hexdigest() != expected:
    raise ValueError("File mismatch. Run this example in an empty folder.")

# adata 是 AnnData 对象，里面存着这 498 个细胞的数据、SNN 图和坐标。
adata = sc.read_h5ad(path)
print(list(adata.obsp))
print(adata.obsp["RNA_snn"].shape)
```

```text
['RNA_snn']
(498, 498)
```

看第一行，这张图叫 `RNA_snn`。第二行的两个 498 对应矩阵的行数和列数。行和列代表的是同一批细胞。比如，第 1 行第 2 列的数值，就反映了前两个细胞的近邻有多少重合。

## 2. 用 `enumerate_louvain()` 列出分群方案

把刚读进来的 AnnData 对象 `adata` 和图名 `RNA_snn` 填进去。建图时，每个细胞都取了 20 个近邻，所以这里填 `k = 20`。至于最后分成几群，不用事先指定。`weights = "jaccard"` 会检查图中的权重是否符合这个近邻数对应的 Jaccard 相似度。

我们先不设上限。把 `r_max` 和 `max_clusters` 都设为 `float("inf")`，Simple Louvain 就会从 0 开始搜索所有非负分辨率，分成多少群都保留。

```python
# fit 是 MMLResult 对象，分群结果存在四个 pandas 数据框里，参数存在一个字典里。
fit = enumerate_louvain(
    adata, graph="RNA_snn", k=20, weights="jaccard",
    r_max=float("inf"), max_clusters=float("inf"),
)
print(type(fit).__name__)
# scores 和 intervals 都是数据框。前者一行记一种分法，后者一行记一个分辨率区间。
print(len(fit.scores))
print(len(fit.intervals))
```

```text
MMLResult
975
992
```

`enumerate_louvain()` 返回一个 **MMLResult 对象**，这里把它取名为 `fit`。想看里面的哪一项，就在 `fit` 后面加一个点，再写上那一项的名字。比如 `fit.scores` 就是评分表。

再看输出的最后两行。**为什么只有 975 种分法，分辨率区间却有 992 个？** 因为同一种分法可能出现在几个不同的区间里。区间表每个区间记一行，评分表里同一种分法只记一次。

| 想查看的内容 | 类型 | 表里记了什么 |
| --- | --- | --- |
| `fit.scores` | pandas 数据框 | 每行一种方案，列出群数和得分 |
| `fit.partitions` | pandas 数据框 | 每行一个细胞，沿着这一行可以看它在不同方案里分到了哪一群 |
| `fit.intervals` | pandas 数据框 | 每个分辨率区间对应哪种方案 |
| `fit.recommendation` | pandas 数据框 | 模块度最高的方案之一，以及能得到它的一个分辨率 |
| `fit.settings` | 字典 | 图名、近邻数等运行参数 |

<a id="3-从评分表里挑一个方案"></a>

## 3. 看看哪种分法的模块度最高

先用 `head(6)` 看看评分表的前六行。这里有两列容易看混。`partition` 是方案编号，`n_clusters` 是群数。

```python
# scores 是 pandas 数据框，这里只取 fit.scores 里要看的四列。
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

拿最后一行来说，**P6 里的 6 是方案编号，旁边的 8 才是群数。** 它的 `is_max` 是 `True`，说明在全部 975 种方案中，P6 的经典模块度最高。

这次正好在前六行就看到了 P6。换成自己的数据，最高分可能排在很后面。用 `scores[scores["is_max"]]` 就能把得分最高的方案都找出来，有并列的也会一起列出。

```python
# 取经典模块度 Q 最高的第一个方案，示例中为 P6。
chosen = scores.loc[scores["is_max"], "partition"].iloc[0]
# fit.partitions 是数据框，每行一个细胞。看 P6 这一列，就知道各个细胞分到了哪一群。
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

左边是细胞名，右边是这个细胞在 P6 里的群号。比如第一个细胞和第五个细胞都标着 1，说明它们分在了同一群。

有了这列群号，就可以直接画图了。如果还想知道分辨率取哪些值会得到 P6，可以运行 `print(fit.intervals[fit.intervals["partition"] == chosen].to_string(index=False))`。

<a id="plot"></a>

<a id="4-用-scplumap-画出选中的分群"></a>

## 4. 用 `sc.pl.umap()` 画图，比较两种分法

现在 `chosen` 里存的是 `"P6"`，所以我们取出 P6 这一列，按细胞名把群号填到 `mml_group` 里。这样即使两边的细胞顺序不一样，群号也不会填错。画图时，告诉 Scanpy 按这一列着色就行。

```python
# labels 是一列群号（pandas Series），用细胞名就能查到对应的群号。
labels = fit.partitions.set_index("cell")[chosen]
# adata.obs 是记录细胞信息的数据框。新加的 mml_group 列是分类变量（pandas Series）。
adata.obs["mml_group"] = labels.reindex(adata.obs_names).astype("category")
print(adata.obs["mml_group"].value_counts().sort_index().tolist())

# colors 是列表，按群号从 1 到 9 依次指定颜色。
colors = ["#33A02C", "#6A3D9A", "#A6CEE3", "#E31A1C", "#B2DF8A",
          "#FB9A99", "#1F78B4", "#B15928", "#FF7F00"]
if labels.nunique() > len(colors):
    colors = None

# 直接保存 PNG，无需关闭绘图窗口。返回 Matplotlib 的 Axes 对象。
def save_umap(column, title):
    ax = sc.pl.umap(adata, color=column, palette=colors, size=14,
                    title=title, show=False)
    output = Path(f"mml-{title}.png")
    if output.exists():
        print("Kept existing", output)
    else:
        ax.figure.savefig(output, dpi=180, bbox_inches="tight", facecolor="white")
        print("Saved", output)
    plt.close(ax.figure)
    return ax

ax = save_umap("mml_group", chosen)
```

```text
[68, 51, 75, 62, 68, 55, 83, 36]
Saved mml-P6.png
```

第 7 群有 **83 个细胞**。这些细胞在 P8 里去了哪里？保留原来的图和 UMAP 坐标，再加一列 P8 的群号，逐个细胞对照。

**为什么选 P8 来比较？** 经典模块度（Q）衡量群内的连接比随机情况下强多少，得分最高的是 P6。调整兰德指数（ARI）衡量分群与原研究九类参考标签的吻合程度。[评分表](../hesc/partition-scores.csv)的 `ARI_reference` 列中，P8 的分数最高（0.973899），P6 为 0.930963。脚本根据这份排名画出 P8，统计细胞的去向，未重新计算 ARI。[评分方法与数据来源](../hesc/methods.zh-CN.md)

```python
# 评分表中 P8 的参考标签 ARI 最高，见 docs/hesc/methods.zh-CN.md。本脚本未重算 ARI。
pair = fit.partitions.set_index("cell")[["P6", "P8"]]
adata.obs["mml_P8"] = pair["P8"].reindex(adata.obs_names).astype("category")
ax8 = save_umap("mml_P8", "P8")

# 查看 P6 第 7 群的细胞在 P8 中分到了哪一群。
in7 = pair["P6"] == 7
stayed = (in7 & (pair["P8"] == 7)).sum()
moved = (in7 & (pair["P8"] == 9)).sum()
print(f"Highest Q: {chosen} ({scores['modularity'].max():.6f})")
print(f"P6 group 7 ({in7.sum()} cells) -> P8 group 7: {stayed}, group 9: {moved}")
print(f"Changed labels: {(pair['P6'] != pair['P8']).sum()} of {len(pair)}")
```

```text
Saved mml-P8.png
Highest Q: P6 (0.863349)
P6 group 7 (83 cells) -> P8 group 7: 63, group 9: 20
Changed labels: 20 of 498
```

| P6 · 8 群 | P8 · 9 群 |
| --- | --- |
| ![P6 的第 7 群有 83 个蓝色细胞](../hesc/scanpy-p6.png) | ![P8 把其中 20 个细胞分入橙色的第 9 群](../hesc/scanpy-p8.png) |

看两张 UMAP 图的左上角。每个点代表一个细胞。同一个细胞在两张图里的位置一样，颜色由群号决定。左图那 83 个蓝点到了右图，有 63 个仍是蓝色，另外 20 个变成了橙色。多出来的第 9 群，就是从原来的第 7 群里分出来的。其余各群的成员都没变。[查看这两张图的完整绘图代码](../hesc/plot.py)

<a id="geometry"></a>

<a id="5-用-scikit-learn-按自己选的几何指标挑分群"></a>

## 5. 用 scikit-learn 给不同的分群方案打分

刚才按模块度选出了 P6。如果换个标准，想看看同一群里的细胞挨得近不近、不同群之间隔得远不远，又该怎么选？

用 [scikit-learn](https://scikit-learn.org/stable/modules/clustering.html#clustering-performance-evaluation) 就可以给已有的方案打分。每次都用同一批细胞的坐标，只换一列群号。这里算距离用的是建图时的 10 个主成分，前面的 UMAP 图只用来看分群结果。

<a id="先决定比较哪些方案"></a>

### 先想想，哪些方案值得比较？

比如，凭以往的经验，你估计这批细胞最多能分成 12 群，那就先比较 2 到 12 群的方案。12 只是这个例子里的上限，你可以按自己的研究问题来定。要算下面这组指标，至少得有两群，也不能每个细胞都单独成群。

```python
import numpy as np
import pandas as pd
from sklearn import metrics

# X 是 NumPy 数组。行按 adata 里的细胞顺序排列，10 列对应 10 个主成分。
X = adata.obsm["X_pca"][:, :10]
# memberships 是分群数据框，细胞顺序和 X 的行顺序一致。
memberships = fit.partitions.set_index("cell").loc[adata.obs_names]
# candidates 是筛选后的数据框，里面是接下来要比较的方案。
candidates = scores[scores["n_clusters"].between(2, 12)]
print(len(candidates))
if candidates.empty:
    raise ValueError("No candidates in this cluster range")
```

```text
27
```

筛完以后，975 种方案里只有 **27 种**需要打分。因为 MML 已经把分群方案都算出来了，这样筛只能节省打分的时间。如果一开始就知道最多想分多少群，可以[在运行 MML 前设好上限](#limits)。

<a id="每个方案只打一次分"></a>

### 给这 27 种方案逐一打分

| `metric` 可以填什么 | 衡量的是什么 | 怎样算好 |
| --- | --- | --- |
| `"CH"` · Calinski–Harabasz | 和群内的差异相比，各群之间的差异有多大 | 越大越好 |
| `"DB"` · Davies–Bouldin | 每个群有多紧凑，和最容易混淆的那个群隔得有多远 | 越小越好 |
| `"silhouette"` · 平均轮廓系数 | 平均来看，细胞离自己所在的群更近，还是离最近的其他群更近 | 越大越好 |

下面这段循环每次取出一种方案的群号，连同细胞坐标一起传给 scikit-learn 的三个评分函数。算完以后，方案编号和三个分数会排在同一行。选好方案，再按编号就能找到对应的那一列群号。

```python
# rows 是个列表。每算完一种方案，就把方案编号和得分存成一个字典，加到列表里。
rows = []
for pid in candidates["partition"]:
    # pid 是方案编号（字符串），比如 "P6"。groups 是这个方案下的一列群号（pandas Series）。
    groups = memberships[pid]
    rows.append({
        "partition": pid,
        "CH": metrics.calinski_harabasz_score(X, groups),
        "DB": metrics.davies_bouldin_score(X, groups),
        "silhouette": metrics.silhouette_score(X, groups),
    })

# geometry 是汇总得分的数据框。每行一种方案，第一列是编号，后面各列是得分。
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

<a id="改一行选择你想用的指标"></a>

### 按你关心的指标选方案

看上表最后一行，P6 的 CH 约为 172.76。在这 6 行里，它的 CH 最高。把其余 21 种也算上呢？下面的代码会用未经四舍五入的分数比较全部 27 种方案。要换指标，只需改 `metric` 这一行，再运行这一段。

```python
# metric 是字符串，可填 "CH"、"DB" 或 "silhouette"。
metric = "CH"
# valid 是数据框，已去掉当前指标得分缺失或为无穷大的方案。
valid = geometry[np.isfinite(geometry[metric])]
if valid.empty:
    raise ValueError("No finite scores for this metric")

# best 是数值。这三个指标中，只有 DB 取最小值。
best = valid[metric].min() if metric == "DB" else valid[metric].max()
# winners 是数据框，列出按这个指标选出的所有最优方案，包括并列的情况。
winners = valid[valid[metric] == best]
print(winners["partition"].tolist())
# 如果只有一种方案得分最好，就把它的编号存到 chosen 里，方便画图。
if len(winners) == 1:
    chosen = winners["partition"].iloc[0]
```

```text
['P6']
```

结果还是 **P6**。它的编号已经存进 `chosen`，重跑[第 4 步](#plot)的第一段代码就能画图。如果有好几种方案并列第一，代码会把它们都列出来。把 `chosen` 依次改成这些方案的编号，就能一张一张地画出来比较。

**如果只看分成 9 群的方案呢？** 把 `.between(2, 12)` 改成 `.eq(9)`，再做一遍第 5 步。同样是 9 群，也有 6 种分法。P11 的 CH 最高，P7 的 DB 最低。可以把这两列群号放在一起，看看哪些细胞分得不一样，再回头看看它们的标志基因。

**为什么要先定一个大致的范围？** 举个极端的例子。如果把 2 到 497 群的 974 种方案都拿来比，DB 最低的是 P974。可它把 498 个细胞分成了 497 群，其中 496 群都只有一个细胞。光凭 DB 最低，很难说每一群都代表一种细胞类型。

<a id="limits"></a>

<a id="6-缩短计算时间"></a>

## 6. 数据量大时，怎样少算一些？

如果你只关心分辨率从 0 到 1、群数不超过 8 的结果，可以在调用 MML 时就把这两个条件写进去。这里还设了 `workers = 2`，最多用两个工作线程。运行时看到 `[0, 1]` 的提示，说明分辨率上限已经生效。

```python
# small 是 MMLResult 对象，保存这次设了上限的分群结果。
small = enumerate_louvain(
    adata, graph="RNA_snn", k=20, weights="jaccard",
    r_max=1, max_clusters=8, workers=2,
)
print(len(small.scores))
```

```text
6
```

这次只剩 6 种方案。P6 还在，P8 却不见了。原因很简单，P8 分了 9 群，分辨率也要高于 1 才会出现。哪怕只设其中一个上限，也会把它排除掉。

调低 `r_max` 可以缩小搜索范围。用 Simple Louvain 时，调低 `max_clusters`（默认值为 101）也能省去一部分计算。在部分 Seurat 模式下，MML 会先算完再按群数筛选，这时限制群数未必会更快。

<a id="seurat"></a>

<a id="7-使用-seurat-louvain-或-leiden"></a>

## 7. 怎么沿用 Seurat 的 Louvain 或 Leiden 算法？

算法编号和 Seurat 5.5 一样。**这里不用填 `resolution`。** 例子里的 `r_max = 1` 是为了让你快些看到结果。MML 会把 0 到 1 之间的分辨率都考虑进去，并不只算分辨率等于 1 的情形。

要搜索所有非负分辨率，删去 `r_max = 1` 即可。如果连群数也不想限制，就把 `max_clusters` 设为 `float("inf")`。

### Louvain

普通 Louvain 选 `"algorithm": 1`。如果你在 Seurat 里用的是带多层细化的 Louvain，把 1 改成 2 即可。

```python
# lou 是 MMLResult 对象。用 seurat_control 这个字典指定算法和参数。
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

换成 Leiden 也用刚才那张图，分辨率范围照旧，只把算法编号改成 4。

```python
# lei 是 MMLResult 对象。用 seurat_control 这个字典指定算法和参数。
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

在这个范围内，Louvain 找到了 6 种分法，Leiden 找到了 7 种。按模块度选，前者选中 P6，后者选中 P7。想把 Leiden 的结果画出来，先运行 `fit = lei` 和 `chosen = "P7"`，再运行[第 4 步](#plot)的第一段代码。

<details>
<summary>想和 Seurat 的结果做比较，哪些设置要保持一致？</summary>

- **Louvain** · 先确认用的是同一张 SNN 图，细胞顺序也相同。随机种子、随机启动次数、迭代上限，以及怎样处理只有一个细胞的群，都要保持一致。默认的模块度函数支持所有非负分辨率。如果用 Seurat 的第二种模块度函数，搜索范围就只有 [0, 1]。
- **Leiden** · 算法 4 对应 Seurat 5.5 中用 `leidenbase` 优化模块度的做法（RBConfiguration）。分群时，矩阵里的每个正值都代表一条权重为 1 的有向边。给分群方案计算经典模块度时，则用原来的加权图，去掉自环。这个模式不适用于 igraph 后端或 CPM 目标函数。

MML 用精确算术，Seurat 用浮点数计算。两个候选群的得分非常接近时，一点点舍入误差就可能让细胞分到不同的群里。每次运行还会重新给方案编号，所以比较两次结果时，最好直接看哪些细胞分在了一起。

</details>

<a id="own"></a>

## 换成自己的数据

每次运行都会重新给方案编号。画图时只需运行[第 4 步](#plot)的第一段代码。第二段专门比较本例的 P6 和 P8，可以跳过。

把 `adata` 换成自己的 AnnData 对象。先看看 `adata.obsp` 里哪一张是 Jaccard SNN 图，再把建图时用的近邻数填到 `k` 里。Scanpy 的 `connectivities` 有时用的是另一种权重，使用前记得核实。

打分时，选你当初建图用的那些主成分。画图前，确认 `adata.obsm["X_umap"]` 里已有 UMAP 坐标。群数和示例不同的话，去掉 `palette=colors`，就可以让 Scanpy 自动配色。

[准备自己的图](../../python/README.zh-CN.md#8-换用自己的图或-anndata-文件) · [免下载的 10 细胞练习](../../python/README.zh-CN.md) · [教学数据说明](../hesc/README.md)

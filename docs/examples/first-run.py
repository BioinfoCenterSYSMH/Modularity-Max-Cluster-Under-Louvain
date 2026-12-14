# Install mml-clustering, scanpy and scikit-learn first. See python.md or python.zh-CN.md.
# 请先按同目录教程安装所需的包。

# 1. Open the graph. 读入教学数据。
from hashlib import sha256
from pathlib import Path
from urllib.request import urlretrieve

import scanpy as sc
import matplotlib.pyplot as plt
from mml_clustering import enumerate_louvain

# url is a string giving the download address.
# url 是字符串，保存下载地址。
url = "https://raw.githubusercontent.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/9b553c25c2057c2d5b9ffee9b991c1ead2575253/docs/hesc/hesc.h5ad"
# path is a Path object. Keep a separate copy for this data version.
# path 是 Path 对象，指定这个版本的教学文件保存在何处。
path = Path("mml-hesc-9b553c2.h5ad")
if not path.exists():
    urlretrieve(url, path)
# expected is the SHA-256 string for this file. Check it before loading.
# expected 是这份教学文件的 SHA-256 校验值（字符串），读入前先核对。
expected = "b0ff80fbf54fa72fe4878a9a22a51c1d8d46946cd0282e14fa0cbc5ed36e324d"
if sha256(path.read_bytes()).hexdigest() != expected:
    raise ValueError("File mismatch. Run this example in an empty folder.")

# adata is an AnnData object containing the cells, graph and coordinates.
# adata 是 AnnData 对象，里面有细胞、邻接图和坐标。
adata = sc.read_h5ad(path)
print(list(adata.obsp))
print(adata.obsp["RNA_snn"].shape)

# 2. Enumerate clusterings. 枚举分群。
# fit is an MMLResult object with four pandas DataFrames and a settings dict.
# fit 是 MMLResult 对象，包含四个 pandas 数据框和一个记录参数的字典。
fit = enumerate_louvain(
    adata, graph="RNA_snn", k=20, weights="jaccard",
    r_max=float("inf"), max_clusters=float("inf"),
)
print(type(fit).__name__)
# scores has one row per clustering. intervals has one per resolution interval.
# scores 数据框每行是一种方案，intervals 数据框每行是一段分辨率区间。
print(len(fit.scores))
print(len(fit.intervals))

# 3. Inspect scores. 查看评分。
# scores is a pandas DataFrame with four columns from fit.scores.
# scores 是从 fit.scores 取出四列组成的 pandas 数据框。
scores = fit.scores[["partition", "n_clusters", "modularity", "is_max"]]
print(scores.head(6))

# 4. Choose an ID. 选择方案编号。
# chosen is a string identifying one clustering.
# chosen 是字符串，保存选中的方案编号。
chosen = "P6"
# fit.partitions is a DataFrame. Each row is a cell, each P column a clustering.
# fit.partitions 是数据框。每行是一个细胞，每个以 P 开头的列是一种方案。
print(fit.partitions[[chosen]].head())

# 5. Plot the labels. 画出细胞分群。
# labels is a pandas Series indexed by cell name, with one cluster number per cell.
# labels 是按细胞名索引的 pandas Series，每个细胞对应一个群号。
labels = fit.partitions.set_index("cell")[chosen]
# mml_group is a categorical Series in adata.obs, the cell metadata DataFrame.
# adata.obs 是细胞信息数据框。新列 mml_group 是按细胞名对齐的分类 Series。
adata.obs["mml_group"] = labels.reindex(adata.obs_names).astype("category")
print(adata.obs["mml_group"].value_counts().sort_index().tolist())

# colors is a list of colors for clusters 1 to 9 in this example.
# colors 是列表，给示例中第 1 到第 9 群依次配色。
colors = ["#33A02C", "#6A3D9A", "#A6CEE3", "#E31A1C", "#B2DF8A",
          "#FB9A99", "#1F78B4", "#B15928", "#FF7F00"]
if labels.nunique() > len(colors):
    colors = None
# ax is the Matplotlib Axes containing the plot.
# ax 是 Matplotlib 的 Axes 对象，表示画出这张图的坐标区。
ax = sc.pl.umap(adata, color="mml_group", palette=colors, size=14,
                title=chosen, show=False)
plt.show()

# To compare P8, change P6 to P8 in step 4 and repeat steps 4 and 5.
# 想比较 P8，把第 4 步的 P6 改为 P8，重跑第 4、5 步。

# 6. Compare 2 to 12 clusters. 比较两群到十二群的方案。
import numpy as np
import pandas as pd
from sklearn import metrics

# X is a NumPy array with 10 PC coordinates per cell in AnnData order.
# X 是 NumPy 数组，按 AnnData 的细胞顺序排列，每个细胞有 10 个主成分坐标。
X = adata.obsm["X_pca"][:, :10]
# memberships is a DataFrame of cluster labels in the same cell order.
# memberships 是分群数据框，按同样的细胞顺序排列。
memberships = fit.partitions.set_index("cell").loc[adata.obs_names]
# candidates is a DataFrame of the clusterings you want to compare.
# candidates 是数据框，只保留你想比较的分群方案。
candidates = scores[scores["n_clusters"].between(2, 12)]
print(len(candidates))
if candidates.empty:
    raise ValueError("No candidates in this cluster range")

# 7. Calculate geometric scores. 计算几何指标。
# rows is a list. The loop adds one dictionary per candidate.
# rows 是列表。循环每次为一种候选方案添加一个字典。
rows = []
for pid in candidates["partition"]:
    # pid is a string such as "P6". groups is a pandas Series of cluster labels.
    # pid 是 "P6" 这样的字符串。groups 是存放这套群号的 pandas Series。
    groups = memberships[pid]
    rows.append({
        "partition": pid,
        "CH": metrics.calinski_harabasz_score(X, groups),
        "DB": metrics.davies_bouldin_score(X, groups),
        "silhouette": metrics.silhouette_score(X, groups),
    })

# geometry is a DataFrame with one row per candidate and one column per score.
# geometry 是数据框，每行是一个候选方案，每个指标占一列。
geometry = pd.DataFrame(rows)
print(geometry.head(6))

# 8. Choose a metric. 按选定指标挑方案。
# metric is a string. Try "CH", "DB" or "silhouette".
# metric 是字符串，可填 "CH"、"DB" 或 "silhouette"。
metric = "CH"
# valid is a DataFrame containing only finite scores for this metric.
# valid 是数据框，只保留所选指标得分为有限数值的方案。
valid = geometry[np.isfinite(geometry[metric])]
if valid.empty:
    raise ValueError("No finite scores for this metric")
# best is a number. Only DB is minimized among these three metrics.
# best 是数值。这三个指标中，只有 DB 取最小值。
best = valid[metric].min() if metric == "DB" else valid[metric].max()
# winners is a DataFrame that includes all ties.
# winners 是数据框，保留全部并列最优的方案。
winners = valid[valid[metric] == best]
print(winners["partition"].tolist())
# With a single winner, use its ID for plotting.
# 只有一个最优方案时，用它的编号作图。
if len(winners) == 1:
    chosen = winners["partition"].iloc[0]

# Rerun step 5 for the winner. If tied, set chosen to each ID in turn.
# 重跑第 5 步可画出胜出方案。如有并列，把 chosen 逐一设为对应编号。

# Optional. Limit the search. 可选，缩小搜索范围。
# small is an MMLResult object containing the limited search.
# small 是 MMLResult 对象，保存限制范围后的结果。
small = enumerate_louvain(
    adata, graph="RNA_snn", k=20, weights="jaccard",
    r_max=1, max_clusters=8, workers=2,
)
print(len(small.scores))

# Optional. Seurat Louvain. 可选，使用 Seurat Louvain。
# lou is an MMLResult object. seurat_control is a dict of algorithm settings.
# lou 是 MMLResult 对象。seurat_control 是指定算法设置的字典。
lou = enumerate_louvain(
    adata, graph="RNA_snn", k=20, weights="jaccard",
    r_max=1, workers=2, louvain_engine="seurat",
    seurat_control={"algorithm": 1},
)
print(len(lou.scores))
print(lou.scores.loc[lou.scores["is_max"], ["partition", "n_clusters", "modularity"]])

# Optional. Leiden. 可选，使用 Leiden。
# lei is an MMLResult object. seurat_control is a dict of algorithm settings.
# lei 是 MMLResult 对象。seurat_control 是指定算法设置的字典。
lei = enumerate_louvain(
    adata, graph="RNA_snn", k=20, weights="jaccard",
    r_max=1, workers=2, louvain_engine="seurat",
    seurat_control={"algorithm": 4},
)
print(len(lei.scores))
print(lei.scores.loc[lei.scores["is_max"], ["partition", "n_clusters", "modularity"]])

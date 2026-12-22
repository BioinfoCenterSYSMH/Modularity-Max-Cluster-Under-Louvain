# Install mml-clustering, scanpy and scikit-learn first. See python.md or python.zh-CN.md.
# 请先按同一文件夹里的教程装好要用的包。
# Run python first-run.py in a fresh folder. Existing PNG files are kept.
# 在新文件夹里运行 python first-run.py，已有的同名 PNG 文件会保留。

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
# path 是 Path 对象，指定示例文件在本地的保存位置。
path = Path("mml-hesc-9b553c2.h5ad")
if not path.exists():
    _ = urlretrieve(url, path)

# expected is the SHA-256 string for this file. Check it before loading.
# expected 是字符串，存着原文件的 SHA-256 校验值。用它检查下载的文件是否完整。
expected = "b0ff80fbf54fa72fe4878a9a22a51c1d8d46946cd0282e14fa0cbc5ed36e324d"
if sha256(path.read_bytes()).hexdigest() != expected:
    raise ValueError("File mismatch. Run this example in an empty folder.")

# adata is an AnnData object containing the cells, graph and coordinates.
# adata 是 AnnData 对象，里面存着这 498 个细胞的数据、SNN 图和坐标。
adata = sc.read_h5ad(path)
print(list(adata.obsp))
print(adata.obsp["RNA_snn"].shape)

# 2. Enumerate clusterings. 列出所有分群方案。
# fit is an MMLResult object with four pandas DataFrames and a settings dict.
# fit 是 MMLResult 对象，分群结果存在四个 pandas 数据框里，参数存在一个字典里。
fit = enumerate_louvain(
    adata, graph="RNA_snn", k=20, weights="jaccard",
    r_max=float("inf"), max_clusters=float("inf"),
)
print(type(fit).__name__)
# scores has one row per clustering. intervals has one per resolution interval.
# scores 和 intervals 都是数据框。前者一行记一种分法，后者一行记一个分辨率区间。
print(len(fit.scores))
print(len(fit.intervals))

# 3. Inspect scores. 查看评分。
# scores is a pandas DataFrame with four columns from fit.scores.
# scores 是 pandas 数据框，这里只取 fit.scores 里要看的四列。
scores = fit.scores[["partition", "n_clusters", "modularity", "is_max"]]
print(scores.head(6))

# 4. Choose an ID. 选择方案编号。
# Select the first maximum of classical modularity Q, here P6.
# 取经典模块度 Q 最高的第一个方案，示例中为 P6。
chosen = scores.loc[scores["is_max"], "partition"].iloc[0]
# fit.partitions is a DataFrame. Each row is a cell, each P column a clustering.
# fit.partitions 是数据框，每行一个细胞。看 P6 这一列，就知道各个细胞分到了哪一群。
print(fit.partitions[[chosen]].head())

# 5. Plot the labels. 画出细胞分群。
# labels is a pandas Series indexed by cell name, with one cluster number per cell.
# labels 是一列群号（pandas Series），用细胞名就能查到对应的群号。
labels = fit.partitions.set_index("cell")[chosen]
# mml_group is a categorical Series in adata.obs, the cell metadata DataFrame.
# adata.obs 是记录细胞信息的数据框。新加的 mml_group 列是分类变量（pandas Series）。
adata.obs["mml_group"] = labels.reindex(adata.obs_names).astype("category")
print(adata.obs["mml_group"].value_counts().sort_index().tolist())

# colors is a list of colors for clusters 1 to 9 in this example.
# colors 是列表，按群号从 1 到 9 依次指定颜色。
colors = ["#33A02C", "#6A3D9A", "#A6CEE3", "#E31A1C", "#B2DF8A",
          "#FB9A99", "#1F78B4", "#B15928", "#FF7F00"]
if labels.nunique() > len(colors):
    colors = None

# Save a PNG without waiting for a plot window to close. Return the Matplotlib Axes.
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

# P8 has the highest reference ARI in docs/hesc/methods.md. This script does not compute ARI.
# 评分表中 P8 的参考标签 ARI 最高，见 docs/hesc/methods.zh-CN.md。本脚本未重算 ARI。
pair = fit.partitions.set_index("cell")[["P6", "P8"]]
adata.obs["mml_P8"] = pair["P8"].reindex(adata.obs_names).astype("category")
ax8 = save_umap("mml_P8", "P8")

# Count cells in P6 group 7 by their group in P8.
# 查看 P6 第 7 群的细胞在 P8 中分到了哪一群。
in7 = pair["P6"] == 7
stayed = (in7 & (pair["P8"] == 7)).sum()
moved = (in7 & (pair["P8"] == 9)).sum()
print(f"Highest Q: {chosen} ({scores['modularity'].max():.6f})")
print(f"P6 group 7 ({in7.sum()} cells) -> P8 group 7: {stayed}, group 9: {moved}")
print(f"Changed labels: {(pair['P6'] != pair['P8']).sum()} of {len(pair)}")

# 6. Compare 2 to 12 clusters. 比较两群到十二群的方案。
import numpy as np
import pandas as pd
from sklearn import metrics

# X is a NumPy array with 10 PC coordinates per cell in AnnData order.
# X 是 NumPy 数组。行按 adata 里的细胞顺序排列，10 列对应 10 个主成分。
X = adata.obsm["X_pca"][:, :10]
# memberships is a DataFrame of cluster labels in the same cell order.
# memberships 是分群数据框，细胞顺序和 X 的行顺序一致。
memberships = fit.partitions.set_index("cell").loc[adata.obs_names]
# candidates is a DataFrame of the clusterings you want to compare.
# candidates 是筛选后的数据框，里面是接下来要比较的方案。
candidates = scores[scores["n_clusters"].between(2, 12)]
print(len(candidates))
if candidates.empty:
    raise ValueError("No candidates in this cluster range")

# 7. Calculate geometric scores. 计算几何指标。
# rows is a list. The loop adds one dictionary per candidate.
# rows 是个列表。每算完一种方案，就把方案编号和得分存成一个字典，加到列表里。
rows = []
for pid in candidates["partition"]:
    # pid is a string such as "P6". groups is a pandas Series of cluster labels.
    # pid 是方案编号（字符串），比如 "P6"。groups 是这个方案下的一列群号（pandas Series）。
    groups = memberships[pid]
    rows.append({
        "partition": pid,
        "CH": metrics.calinski_harabasz_score(X, groups),
        "DB": metrics.davies_bouldin_score(X, groups),
        "silhouette": metrics.silhouette_score(X, groups),
    })

# geometry is a DataFrame with one row per candidate and one column per score.
# geometry 是汇总得分的数据框。每行一种方案，第一列是编号，后面各列是得分。
geometry = pd.DataFrame(rows)
print(geometry.head(6))

# 8. Choose a metric. 按选定指标挑方案。
# metric is a string. Try "CH", "DB" or "silhouette".
# metric 是字符串，可填 "CH"、"DB" 或 "silhouette"。
metric = "CH"
# valid is a DataFrame containing only finite scores for this metric.
# valid 是数据框，已去掉当前指标得分缺失或为无穷大的方案。
valid = geometry[np.isfinite(geometry[metric])]
if valid.empty:
    raise ValueError("No finite scores for this metric")

# best is a number. Only DB is minimized among these three metrics.
# best 是数值。这三个指标中，只有 DB 取最小值。
best = valid[metric].min() if metric == "DB" else valid[metric].max()
# winners is a DataFrame that includes all ties.
# winners 是数据框，列出按这个指标选出的所有最优方案，包括并列的情况。
winners = valid[valid[metric] == best]
print(winners["partition"].tolist())
# With a single winner, use its ID for plotting.
# 如果只有一种方案得分最好，就把它的编号存到 chosen 里，方便画图。
if len(winners) == 1:
    chosen = winners["partition"].iloc[0]

# Repeat step 5 through the first save_umap call for each winner.
# 把 chosen 设为要看的方案编号，重跑第 5 步至第一次调用 save_umap 即可。

# Optional. Limit the search. 可选，缩小搜索范围。
# small is an MMLResult object containing the limited search.
# small 是 MMLResult 对象，保存这次设了上限的分群结果。
small = enumerate_louvain(
    adata, graph="RNA_snn", k=20, weights="jaccard",
    r_max=1, max_clusters=8, workers=2,
)
print(len(small.scores))

# Optional. Seurat Louvain. 可选，使用 Seurat Louvain。
# lou is an MMLResult object. seurat_control is a dict of algorithm settings.
# lou 是 MMLResult 对象。用 seurat_control 这个字典指定算法和参数。
lou = enumerate_louvain(
    adata, graph="RNA_snn", k=20, weights="jaccard",
    r_max=1, workers=2, louvain_engine="seurat",
    seurat_control={"algorithm": 1},
)
print(len(lou.scores))
print(lou.scores.loc[lou.scores["is_max"], ["partition", "n_clusters", "modularity"]])

# Optional. Leiden. 可选，使用 Leiden。
# lei is an MMLResult object. seurat_control is a dict of algorithm settings.
# lei 是 MMLResult 对象。用 seurat_control 这个字典指定算法和参数。
lei = enumerate_louvain(
    adata, graph="RNA_snn", k=20, weights="jaccard",
    r_max=1, workers=2, louvain_engine="seurat",
    seurat_control={"algorithm": 4},
)
print(len(lei.scores))
print(lei.scores.loc[lei.scores["is_max"], ["partition", "n_clusters", "modularity"]])

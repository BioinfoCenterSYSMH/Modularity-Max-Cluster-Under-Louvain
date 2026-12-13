# Run after installing MML. 安装 MML 后，按顺序运行。

# 1. Load the graph and check the cell order. 读入图并核对细胞顺序。
from mml_clustering import load_example, enumerate_louvain

snn, cells, k = load_example("ten_cells")
print(snn.shape)
print(cells[:3])
print(k)

# 2. Search all resolutions and cluster counts. 搜索全部分辨率和群数。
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

# 3. Read the first five scores. 查看前五行得分。
print(fit.scores.head())

# 4. Which resolutions produce P5? 看哪些分辨率能得到 P5。
print(fit.intervals.head())

# 5. Which group contains cell7? 比较 cell7 的归属。
print(fit.partitions[["P4", "P5"]].head(8))

# 6. Use P5 and count the cells in each cluster. 统计 P5 各群的细胞数。
labels = fit.partitions["P5"]
print(labels.value_counts().sort_index())

# 7. Optional. Limit the search. 可选，限制搜索范围和群数。
small = enumerate_louvain(
    snn, cell_names=cells, k=k, weights="jaccard",
    r_max=1, max_clusters=3, workers=2,
)
print(len(small.scores))

# 8. Optional. Enumerate Seurat Louvain solutions. 可选，枚举 Seurat Louvain 分群方案。
louvain = enumerate_louvain(
    snn, cell_names=cells, k=k,
    louvain_engine="seurat",
    seurat_control={"algorithm": 1},
)
print(len(louvain.scores))
print(louvain.scores.loc[louvain.scores["is_max"]])

# 9. Optional. Enumerate Leiden solutions. 可选，枚举 Leiden 分群方案。
leiden = enumerate_louvain(
    snn, cell_names=cells, k=k,
    louvain_engine="seurat",
    seurat_control={"algorithm": 4},
)
print(len(leiden.scores))
print(leiden.scores.loc[leiden.scores["is_max"]])

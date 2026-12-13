# Run after installing MML. 安装 MML 后，按顺序运行。

# 1. Load the 80-cell Seurat object and inspect the graph. 读入示例并核对图名。
library(MML)
pbmc <- SeuratObject::pbmc_small
print(SeuratObject::Graphs(pbmc))
print(dim(pbmc[["RNA_snn"]]))

# 2. Search all resolutions and extract the results. 穷举分群并取出结果。
clustered <- EnumerateLouvain(
  object = pbmc,
  graph = "RNA_snn",
  k = 30,
  weights = "jaccard",
  r_max = Inf,
  max_clusters = Inf
)

fit <- MMLResults(clustered)
print(names(fit))

# 3. Count clusterings and resolution intervals. 统计方案数与区间数。
print(nrow(fit$scores))
print(nrow(fit$intervals))

# 4. Read the first six scores. 查看前六行评分。
scores <- fit$scores[c("partition", "n_clusters", "modularity", "is_max")]
print(head(scores))

# 5. Show every maximum, including ties. 查看所有最高分方案。
print(subset(scores, is_max))

# 6. P6 is the winner here. Inspect the first five labels. 看 P6 的前五个细胞。
print(head(fit$partitions["P6"], 5))

# 7. Add the labels to this object and count the cells. 保存标签并统计群大小。
clustered$mml_group <- fit$partitions$P6
print(table(clustered$mml_group))

# 8. Optional. Limit the search. 可选，限制搜索范围和群数。
small <- EnumerateLouvain(
  object = pbmc, graph = "RNA_snn", k = 30, weights = "jaccard",
  r_max = 1, max_clusters = 3, workers = 2
)
print(nrow(MMLResults(small)$scores))

# 9. Optional. Enumerate Seurat Louvain solutions. 可选，枚举 Seurat Louvain 分群方案。
lou_obj <- EnumerateLouvain(
  object = pbmc, graph = "RNA_snn", k = 30,
  louvain_engine = "seurat",
  seurat.control = list(algorithm = 1)
)
lou <- MMLResults(lou_obj)
print(nrow(lou$scores))
print(subset(lou$scores, is_max, select = c(partition, n_clusters, modularity)))

# 10. Optional. Enumerate Leiden solutions. 可选，枚举 Leiden 分群方案。
lei_obj <- EnumerateLouvain(
  object = pbmc, graph = "RNA_snn", k = 30,
  louvain_engine = "seurat",
  seurat.control = list(algorithm = 4)
)
lei <- MMLResults(lei_obj)
print(nrow(lei$scores))
print(subset(lei$scores, is_max, select = c(partition, n_clusters, modularity)))

# Install MML, Seurat, clusterCrit and cluster first. See r.md or r.zh-CN.md.
# 请先按同一文件夹里的教程装好要用的包。
# Run Rscript first-run.R in a fresh folder. Existing PNG files are kept.
# 在新文件夹里运行 Rscript first-run.R，已有的同名 PNG 文件会保留。

# 1. Open the graph. 读入教学数据。
library(Seurat)
library(MML)

# url and path are strings giving the download address and a temporary file.
# url 和 path 都是字符串。前者是下载地址，后者是临时文件的路径。
url <- "https://raw.githubusercontent.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/9b553c25c2057c2d5b9ffee9b991c1ead2575253/docs/hesc/hesc.rds"
path <- tempfile(fileext = ".rds")
download.file(url, path, mode = "wb", quiet = TRUE)
# expected is the SHA-256 string for this file. Check it before loading.
# expected 是字符串，存着原文件的 SHA-256 校验值。用它检查下载的文件是否完整。
expected <- "f91ce558b11f5e15e03001556028b973bbb7ed6f95dfafbe7512c375db82a78c"
if (digest::digest(file = path, algo = "sha256") != expected) {
  stop("The file does not match the tutorial. Download it again.")
}

# hesc is a Seurat object containing the cells, graph and coordinates.
# hesc 是 Seurat 对象，里面存着这 498 个细胞的数据、SNN 图和坐标。
hesc <- readRDS(path)
print(Graphs(hesc))
print(dim(hesc[["RNA_snn"]]))

# 2. Enumerate clusterings. 列出所有分群方案。
# clustered is a Seurat object with MML results added.
# clustered 也是 Seurat 对象，里面多了这次的分群结果。
clustered <- EnumerateLouvain(
  object = hesc, graph = "RNA_snn", k = 20,
  weights = "jaccard", r_max = Inf, max_clusters = Inf
)

# fit is a list containing four data frames and a list of settings.
# fit 是个列表，前四项是数据框，最后一项是记录参数的列表。
fit <- MMLResults(clustered)
print(names(fit))
# scores has one row per clustering. intervals has one per resolution interval.
# scores 和 intervals 都是数据框。前者一行记一种分法，后者一行记一个分辨率区间。
print(nrow(fit$scores))
print(nrow(fit$intervals))

# 3. Inspect scores. 查看评分。
# scores is a data frame with four columns from fit$scores.
# scores 是个数据框，这里只取 fit$scores 里要看的四列。
scores <- fit$scores[c("partition", "n_clusters", "modularity", "is_max")]
print(head(scores))

# 4. Choose an ID. 选择方案编号。
# Select the first maximum of classical modularity Q, here P6.
# 取经典模块度 Q 最高的第一个方案，示例中为 P6。
chosen <- scores$partition[scores$is_max][1]
# fit$partitions is a data frame. Each row is a cell, each P column a clustering.
# fit$partitions 是数据框，每行一个细胞。看 P6 这一列，就知道各个细胞分到了哪一群。
print(head(fit$partitions[chosen], 5))

# 5. Plot the labels. 画出细胞分群。
# labels is an integer vector named by cell, with one cluster number per cell.
# labels 是一个整数向量，记下了每个细胞的群号，可以用细胞名来查。
labels <- setNames(fit$partitions[[chosen]], fit$partitions$cell)
# mml_group is a factor. Match by cell name and treat cluster numbers as categories.
# mml_group 是因子。按细胞名填入群号，画图时每一群用一种颜色。
clustered$mml_group <- factor(labels[colnames(clustered)])
print(table(clustered$mml_group))

# colors is a character vector of colors for clusters 1 to 9 in this example.
# colors 是字符向量，按群号从 1 到 9 依次指定颜色。
colors <- c("#33A02C", "#6A3D9A", "#A6CEE3", "#E31A1C", "#B2DF8A",
          "#FB9A99", "#1F78B4", "#B15928", "#FF7F00")
if (nlevels(clustered$mml_group) > length(colors)) colors <- NULL

# Save a PNG and return the plot. Use print(p) to view it in RStudio.
# 保存 PNG 并返回绘图对象。在 RStudio 里可以用 print(p) 查看。
save_umap <- function(column, title) {
  p <- DimPlot(clustered, reduction = "umap", group.by = column,
               cols = colors, pt.size = 0.9, stroke.size = 0) + ggplot2::ggtitle(title)
  output <- paste0("mml-", title, ".png")
  if (file.exists(output)) {
    cat("Kept existing", output, "\n")
  } else {
    ggplot2::ggsave(output, plot = p, width = 7, height = 6, dpi = 180, bg = "white")
    cat("Saved", output, "\n")
  }
  invisible(p)
}

p <- save_umap("mml_group", chosen)

# P8 has the highest reference ARI in docs/hesc/methods.md. This script does not compute ARI.
# 评分表中 P8 的参考标签 ARI 最高，见 docs/hesc/methods.zh-CN.md。本脚本未重算 ARI。
pair <- fit$partitions[c("cell", "P6", "P8")]
labels8 <- setNames(pair$P8, pair$cell)
clustered$mml_P8 <- factor(labels8[colnames(clustered)])
p8 <- save_umap("mml_P8", "P8")

# Count cells in P6 group 7 by their group in P8.
# 查看 P6 第 7 群的细胞在 P8 中分到了哪一群。
in7 <- pair$P6 == 7
stayed <- sum(in7 & pair$P8 == 7)
moved <- sum(in7 & pair$P8 == 9)
cat(sprintf("Highest Q: %s (%.6f)\n", chosen, max(scores$modularity)))
cat(sprintf("P6 group 7 (%d cells) -> P8 group 7: %d, group 9: %d\n", sum(in7), stayed, moved))
cat(sprintf("Changed labels: %d of %d\n", sum(pair$P6 != pair$P8), nrow(pair)))

# 6. Compare 2 to 12 clusters. 比较两群到十二群的方案。
# x is a numeric matrix of 10 PC coordinates per cell, in membership table order.
# x 是数值矩阵。行按分群表里的细胞顺序排列，10 列对应 10 个主成分。
x <- Embeddings(clustered, "pca")[fit$partitions$cell, 1:10, drop = FALSE]
# candidates is a data frame of the clusterings you want to compare.
# candidates 是筛选后的数据框，里面是接下来要比较的方案。
candidates <- subset(scores, n_clusters >= 2 & n_clusters <= 12)
print(nrow(candidates))
stopifnot(nrow(candidates) > 0)

# 7. Calculate geometric scores. 计算几何指标。
# distances is a dist object. Reuse the same cell distances for every clustering.
# distances 是 dist 对象。细胞之间的距离算一次就够了，各种分法都能用。
distances <- dist(x)
# rows is a list. The loop adds a one-row data frame for each candidate.
# rows 是个列表。每算完一种方案，就往里放一个只有一行的数据框。
rows <- list()
for (id in candidates$partition) {
  # id is a string such as "P6". groups is the corresponding integer vector.
  # id 是方案编号（字符串），比如 "P6"。groups 是整数向量，记录每个细胞的群号。
  groups <- as.integer(factor(fit$partitions[[id]]))
  # values is a named list of three scores returned by clusterCrit.
  # values 是 clusterCrit 返回的列表，按指标名称就能取出相应的分数。
  values <- clusterCrit::intCriteria(
    x, groups, c("Calinski_Harabasz", "Davies_Bouldin", "Dunn")
  )
  rows[[id]] <- data.frame(
    partition = id, CH = values$calinski_harabasz,
    DB = values$davies_bouldin, Dunn = values$dunn,
    silhouette = mean(cluster::silhouette(groups, distances)[, "sil_width"])
  )
}
# geometry is a data frame with one row per candidate and one column per score.
# geometry 是汇总得分的数据框。每行一种方案，第一列是编号，后面各列是得分。
geometry <- do.call(rbind, rows)
print(head(geometry))

# 8. Choose a metric. 按选定指标挑方案。
# metric is a string. Try "CH", "DB", "Dunn" or "silhouette".
# metric 是字符串，可填 "CH"、"DB"、"Dunn" 或 "silhouette"。
metric <- "CH"
# valid is a data frame containing only finite scores for this metric.
# valid 是数据框，已去掉当前指标得分缺失或为无穷大的方案。
valid <- geometry[is.finite(geometry[[metric]]), ]
stopifnot(nrow(valid) > 0)
# best is a number. Only DB is minimized among these four metrics.
# best 是数值。这四个指标中，只有 DB 取最小值。
best <- if (metric == "DB") min(valid[[metric]]) else max(valid[[metric]])
# winners is a data frame that includes all ties.
# winners 是数据框，列出按这个指标选出的所有最优方案，包括并列的情况。
winners <- valid[valid[[metric]] == best, ]
print(winners$partition)
# With a single winner, use its ID for plotting.
# 如果只有一种方案得分最好，就把它的编号存到 chosen 里，方便画图。
if (nrow(winners) == 1) chosen <- winners$partition[1]

# Repeat step 5 through the first save_umap call for each winner.
# 把 chosen 设为要看的方案编号，重跑第 5 步至第一次调用 save_umap 即可。

# Optional. Limit the search. 可选，缩小搜索范围。
# small is a Seurat object containing the limited search.
# small 是 Seurat 对象，保存这次设了上限的分群结果。
small <- EnumerateLouvain(
  object = hesc, graph = "RNA_snn", k = 20, weights = "jaccard",
  r_max = 1, max_clusters = 8, workers = 2
)
print(nrow(MMLResults(small)$scores))

# Optional. Seurat Louvain. 可选，使用 Seurat Louvain。
# lou_obj is a Seurat object. seurat.control is a list of algorithm settings.
# lou_obj 是 Seurat 对象。用 seurat.control 这个列表指定算法和参数。
lou_obj <- EnumerateLouvain(
  object = hesc, graph = "RNA_snn", k = 20, weights = "jaccard",
  r_max = 1, workers = 2, louvain_engine = "seurat",
  seurat.control = list(algorithm = 1)
)
# lou is a list. Its scores data frame has one row per clustering.
# lou 是列表。数一数 lou$scores 这个数据框有几行，就知道有几种分法了。
lou <- MMLResults(lou_obj)
print(nrow(lou$scores))
print(subset(lou$scores, is_max, select = c(partition, n_clusters, modularity)))

# Optional. Leiden. 可选，使用 Leiden。
# lei_obj is a Seurat object. seurat.control is a list of algorithm settings.
# lei_obj 是 Seurat 对象。用 seurat.control 这个列表指定算法和参数。
lei_obj <- EnumerateLouvain(
  object = hesc, graph = "RNA_snn", k = 20, weights = "jaccard",
  r_max = 1, workers = 2, louvain_engine = "seurat",
  seurat.control = list(algorithm = 4)
)
# lei is a list. Its scores data frame has one row per clustering.
# lei 是列表。数一数 lei$scores 这个数据框有几行，就知道有几种分法了。
lei <- MMLResults(lei_obj)
print(nrow(lei$scores))
print(subset(lei$scores, is_max, select = c(partition, n_clusters, modularity)))

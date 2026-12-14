# Install MML, Seurat, clusterCrit and cluster first. See r.md or r.zh-CN.md.
# 请先按同目录教程安装所需的包。

# 1. Open the graph. 读入教学数据。
library(Seurat)
library(MML)

# url and path are strings giving the download address and a temporary file.
# url 和 path 是字符串，分别保存下载地址和临时文件名。
url <- "https://raw.githubusercontent.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/9b553c25c2057c2d5b9ffee9b991c1ead2575253/docs/hesc/hesc.rds"
path <- tempfile(fileext = ".rds")
download.file(url, path, mode = "wb", quiet = TRUE)
# expected is the SHA-256 string for this file. Check it before loading.
# expected 是这份教学文件的 SHA-256 校验值（字符串），读入前先核对。
expected <- "f91ce558b11f5e15e03001556028b973bbb7ed6f95dfafbe7512c375db82a78c"
if (digest::digest(file = path, algo = "sha256") != expected) {
  stop("The file does not match the tutorial. Download it again.")
}

# hesc is a Seurat object containing the cells, graph and coordinates.
# hesc 是 Seurat 对象，里面有细胞、邻接图和坐标。
hesc <- readRDS(path)
print(Graphs(hesc))
print(dim(hesc[["RNA_snn"]]))

# 2. Enumerate clusterings. 枚举分群。
# clustered is a Seurat object with MML results added.
# clustered 是保存了 MML 结果的 Seurat 对象。
clustered <- EnumerateLouvain(
  object = hesc, graph = "RNA_snn", k = 20,
  weights = "jaccard", r_max = Inf, max_clusters = Inf
)

# fit is a list containing four data frames and a list of settings.
# fit 是列表，里面有四个数据框和一个记录参数的列表。
fit <- MMLResults(clustered)
print(names(fit))
# scores has one row per clustering. intervals has one per resolution interval.
# scores 数据框每行是一种方案，intervals 数据框每行是一段分辨率区间。
print(nrow(fit$scores))
print(nrow(fit$intervals))

# 3. Inspect scores. 查看评分。
# scores is a data frame with four columns from fit$scores.
# scores 是从 fit$scores 取出四列组成的数据框。
scores <- fit$scores[c("partition", "n_clusters", "modularity", "is_max")]
print(head(scores))

# 4. Choose an ID. 选择方案编号。
# chosen is a character string identifying one clustering.
# chosen 是字符串，保存选中的方案编号。
chosen <- "P6"
# fit$partitions is a data frame. Each row is a cell, each P column a clustering.
# fit$partitions 是数据框。每行是一个细胞，每个以 P 开头的列是一种方案。
print(head(fit$partitions[chosen], 5))

# 5. Plot the labels. 画出细胞分群。
# labels is an integer vector named by cell, with one cluster number per cell.
# labels 是带细胞名的整数向量，每个细胞对应一个群号。
labels <- setNames(fit$partitions[[chosen]], fit$partitions$cell)
# mml_group is a factor. Match by cell name and treat cluster numbers as categories.
# mml_group 是因子。按细胞名对齐后，把群号当作类别。
clustered$mml_group <- factor(labels[colnames(clustered)])
print(table(clustered$mml_group))

# colors is a character vector of colors for clusters 1 to 9 in this example.
# colors 是字符向量，给示例中第 1 到第 9 群依次配色。
colors <- c("#33A02C", "#6A3D9A", "#A6CEE3", "#E31A1C", "#B2DF8A",
          "#FB9A99", "#1F78B4", "#B15928", "#FF7F00")
if (nlevels(clustered$mml_group) > length(colors)) colors <- NULL
# p is a patchwork plot object. print() displays it.
# p 是 patchwork 绘图对象，用 print() 显示。
p <- DimPlot(clustered, reduction = "umap", group.by = "mml_group",
             cols = colors, pt.size = 0.9, stroke.size = 0) + ggplot2::ggtitle(chosen)
print(p)

# To compare P8, change P6 to P8 in step 4 and repeat steps 4 and 5.
# 想比较 P8，把第 4 步的 P6 改为 P8，重跑第 4、5 步。

# 6. Compare 2 to 12 clusters. 比较两群到十二群的方案。
# x is a numeric matrix of 10 PC coordinates per cell, in membership table order.
# x 是数值矩阵，按分群表的细胞顺序排列，每个细胞有 10 个主成分坐标。
x <- Embeddings(clustered, "pca")[fit$partitions$cell, 1:10, drop = FALSE]
# candidates is a data frame of the clusterings you want to compare.
# candidates 是数据框，只保留你想比较的分群方案。
candidates <- subset(scores, n_clusters >= 2 & n_clusters <= 12)
print(nrow(candidates))
stopifnot(nrow(candidates) > 0)

# 7. Calculate geometric scores. 计算几何指标。
# distances is a dist object. Reuse the same cell distances for every clustering.
# distances 是 dist 对象，存放细胞两两之间的距离，所有方案共用。
distances <- dist(x)
# rows is a list. The loop adds a one-row data frame for each candidate.
# rows 是列表。循环每次为一种候选方案添加一个单行数据框。
rows <- list()
for (id in candidates$partition) {
  # id is a string such as "P6". groups is the corresponding integer vector.
  # id 是 "P6" 这样的字符串。groups 是这个方案对应的整数群号向量。
  groups <- as.integer(factor(fit$partitions[[id]]))
  # values is a named list of three scores returned by clusterCrit.
  # values 是 clusterCrit 返回的列表，含三个带名称的分数。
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
# geometry 是数据框，每行是一个候选方案，每个指标占一列。
geometry <- do.call(rbind, rows)
print(head(geometry))

# 8. Choose a metric. 按选定指标挑方案。
# metric is a string. Try "CH", "DB", "Dunn" or "silhouette".
# metric 是字符串，可填 "CH"、"DB"、"Dunn" 或 "silhouette"。
metric <- "CH"
# valid is a data frame containing only finite scores for this metric.
# valid 是数据框，只保留所选指标得分为有限数值的方案。
valid <- geometry[is.finite(geometry[[metric]]), ]
stopifnot(nrow(valid) > 0)
# best is a number. Only DB is minimized among these four metrics.
# best 是数值。这四个指标中，只有 DB 取最小值。
best <- if (metric == "DB") min(valid[[metric]]) else max(valid[[metric]])
# winners is a data frame that includes all ties.
# winners 是数据框，保留全部并列最优的方案。
winners <- valid[valid[[metric]] == best, ]
print(winners$partition)
# With a single winner, use its ID for plotting.
# 只有一个最优方案时，用它的编号作图。
if (nrow(winners) == 1) chosen <- winners$partition[1]

# Rerun step 5 for the winner. If tied, set chosen to each ID in turn.
# 重跑第 5 步可画出胜出方案。如有并列，把 chosen 逐一设为对应编号。

# Optional. Limit the search. 可选，缩小搜索范围。
# small is a Seurat object containing the limited search.
# small 是 Seurat 对象，保存限制范围后的结果。
small <- EnumerateLouvain(
  object = hesc, graph = "RNA_snn", k = 20, weights = "jaccard",
  r_max = 1, max_clusters = 8, workers = 2
)
print(nrow(MMLResults(small)$scores))

# Optional. Seurat Louvain. 可选，使用 Seurat Louvain。
# lou_obj is a Seurat object. seurat.control is a list of algorithm settings.
# lou_obj 是 Seurat 对象。seurat.control 是指定算法设置的列表。
lou_obj <- EnumerateLouvain(
  object = hesc, graph = "RNA_snn", k = 20, weights = "jaccard",
  r_max = 1, workers = 2, louvain_engine = "seurat",
  seurat.control = list(algorithm = 1)
)
# lou is a list. Its scores data frame has one row per clustering.
# lou 是列表。其中的 scores 数据框每行是一种分群方案。
lou <- MMLResults(lou_obj)
print(nrow(lou$scores))
print(subset(lou$scores, is_max, select = c(partition, n_clusters, modularity)))

# Optional. Leiden. 可选，使用 Leiden。
# lei_obj is a Seurat object. seurat.control is a list of algorithm settings.
# lei_obj 是 Seurat 对象。seurat.control 是指定算法设置的列表。
lei_obj <- EnumerateLouvain(
  object = hesc, graph = "RNA_snn", k = 20, weights = "jaccard",
  r_max = 1, workers = 2, louvain_engine = "seurat",
  seurat.control = list(algorithm = 4)
)
# lei is a list. Its scores data frame has one row per clustering.
# lei 是列表。其中的 scores 数据框每行是一种分群方案。
lei <- MMLResults(lei_obj)
print(nrow(lei$scores))
print(subset(lei$scores, is_max, select = c(partition, n_clusters, modularity)))

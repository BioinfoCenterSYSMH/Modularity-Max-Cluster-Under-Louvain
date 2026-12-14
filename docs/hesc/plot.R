# Reproduce the two Seurat panels from the tutorial. Run in docs/hesc.
# 在 docs/hesc 目录中运行，重绘教程中的两张 Seurat 图。
library(Seurat)
library(MML)
library(ggplot2)

hesc <- readRDS("hesc.rds")  # Seurat object / Seurat 对象
clustered <- EnumerateLouvain(  # Seurat object with MML results / 含结果的 Seurat 对象
  object = hesc, graph = "RNA_snn", k = 20, weights = "jaccard",
  r_max = Inf, max_clusters = Inf
)
fit <- MMLResults(clustered)  # R list / R 列表
# fit$partitions is a data frame with one row per cell. 每行一个细胞的数据框。
colors <- c("#33A02C", "#6A3D9A", "#A6CEE3", "#E31A1C", "#B2DF8A",
          "#FB9A99", "#1F78B4", "#B15928", "#FF7F00")  # Paired
titles <- c(P6 = "P6 groups 498 cells into eight clusters",
            P8 = "P8 splits cluster 7 into two groups")
mm <- 1 / 25.4
for (chosen in names(titles)) {
  # Named integer vector / 以细胞名为名称的整数向量
  labels <- setNames(fit$partitions[[chosen]], fit$partitions$cell)
  clustered$mml_group <- factor(labels[colnames(clustered)])  # factor / 因子
  stopifnot(!anyNA(clustered$mml_group), length(labels) == 498)
  # A single ggplot object / 一张 ggplot 图
  panel <- DimPlot(clustered, reduction = "umap", group.by = "mml_group",
                   cols = colors, pt.size = 0.9, stroke.size = 0, combine = FALSE)[[1]] +
    labs(title = titles[[chosen]], x = "UMAP 1", y = "UMAP 2", colour = "Cluster") +
    scale_x_continuous(breaks = seq(-10, 15, 5)) +
    scale_y_continuous(breaks = seq(-10, 10, 5)) +
    coord_fixed(xlim = c(-12.5, 16.5), ylim = c(-12, 12), expand = FALSE) +
    guides(colour = guide_legend(override.aes = list(size = 1.8))) +
    theme_classic(base_family = "Arial", base_size = 7) +
    theme(text = element_text(colour = "black"),
          plot.title = element_text(size = 7, face = "bold", margin = margin(b = 5)),
          axis.title = element_text(size = 7), axis.text = element_text(size = 6, colour = "black"),
          axis.line = element_line(linewidth = 0.22), axis.ticks = element_line(linewidth = 0.22),
          axis.ticks.length = unit(1, "mm"), legend.key.size = unit(4.3, "mm"),
          legend.title = element_text(size = 7), legend.text = element_text(size = 6),
          legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(2.5, "mm"),
          plot.margin = margin(5, 6, 4, 5))
  dots <- ggplot_build(panel)$data[[1]]
  stopifnot(nrow(dots) == 498, all(dots$colour == colors[labels[colnames(clustered)]]))
  stem <- paste0("seurat-", tolower(chosen))
  for (dpi in c(300, 600)) {
    ragg::agg_png(paste0(stem, "-", dpi, ".png"), 89, 73, units = "mm", res = dpi)
    print(panel)
    dev.off()
    ragg::agg_tiff(paste0(stem, "-", dpi, ".tiff"), 89, 73, units = "mm",
                   res = dpi, compression = "lzw")
    print(panel)
    dev.off()
  }
  cairo_pdf(paste0(stem, ".pdf"), width = 89 * mm, height = 73 * mm, family = "Arial")
  print(panel)
  dev.off()
  svglite::svglite(paste0(stem, ".svg"), width = 89 * mm, height = 73 * mm)
  print(panel)
  dev.off()
}
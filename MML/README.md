# MML for R

[Installation and examples](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain#r) · [中文安装与示例](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/blob/main/README.zh-CN.md#r) · [Package downloads](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/latest)

## Which cells change groups? · 哪个细胞换了群？

Both P4 and P5 divide the ten example cells into three groups. Compare their memberships to see why the cluster count alone cannot identify a partition.

内置示例的 P4 和 P5 都把 10 个细胞分成 3 群。逐个细胞比较，就能看出两种方案差在哪里。

```r
library(MML)
obj <- VerifyLouvainExample("ten_cells")
fit <- MMLResults(obj)
subset(fit$partitions, P4 != P5, select = c(cell, P4, P5))
subset(fit$intervals, partition %in% c("P4", "P5", "P8"))
subset(fit$scores, is_max)
```

Only `cell7` changes groups. P5 has the highest classical modularity. P8 occurs only at the exact fraction 45/17. In `intervals`, `lower_closed` and `upper_closed` tell you whether the corresponding endpoint belongs to that row.

只有 `cell7` 换了群。P5 的经典模块度最高，P8 则只在 45/17 这一个分辨率出现。`intervals` 中的 `lower_closed` 和 `upper_closed` 分别说明该行是否包含左、右端点。

## Use a Seurat graph · 使用 Seurat 的图

For your own data, replace `obj` with the object returned by `FindNeighbors()`. Set `graph` to its SNN graph name and `k` to the `k.param` you used. The example graph uses three neighbors.

换成自己的数据时，传入 `FindNeighbors()` 返回的对象，填写实际的 SNN 图名，把 `k` 设为建图时的 `k.param`。示例图用了 3 个近邻。

```r
run <- EnumerateLouvain(obj, graph = "RNA_snn", k = 3L,
                        weights = "jaccard", r_max = 1,
                        max_clusters = 3L, workers = 2L)
res <- MMLResults(run)
id <- res$recommendation$representative_partition
run$mml_group <- res$partitions[[id]]
table(run$mml_group)
```

Use `r_max = Inf, max_clusters = Inf` to include all nonnegative resolutions and every cluster count. The default cap is 101. For strict Jaccard weights use `weights = "jaccard"`. The default `"auto"` can approximate the graph. Inspect `res$settings$auto_weights` after an automatic run. To preserve stored binary weights, omit `k` and use `weights = "stored"`.

设置 `r_max = Inf, max_clusters = Inf` 可覆盖所有非负分辨率和所有群数。默认最多保留 101 群。`"jaccard"` 严格核对 Jaccard 权重。默认 `"auto"` 可能近似处理权重，可在运行后查看 `res$settings$auto_weights`。要沿用存储的二进制权重，请省略 `k` 并设置 `weights = "stored"`。

## Seurat Louvain and Leiden · 切换聚类算法

```r
query <- function(algorithm) {
  out <- EnumerateLouvain(
    obj, graph = "RNA_snn", k = 3L, weights = "jaccard",
    louvain_engine = "seurat", max_clusters = Inf,
    seurat.control = list(algorithm = algorithm, resolution = 0.8,
                          random.seed = 1L, n.iter = 10L)
  )
  MMLResults(out)
}
lou <- query(1L)
lei <- query(4L)
lou$queries
lei$query_idents
```

Use `1L` for Louvain, `2L` for Louvain with multilevel refinement and `4L` for Leiden. `resolution` queries the path. Use `r_max` to limit the search. Match the graph, seed and iteration settings of `FindClusters()`. Exact arithmetic can resolve near ties differently from Seurat 5.5.

`1L` 是 Louvain，`2L` 增加多层细化，`4L` 是 Leiden。`resolution` 查询指定位置，`r_max` 限制搜索范围。与 `FindClusters()` 比较时，请使用相同的图、种子和迭代设置。接近平局时，精确算术可能与 Seurat 5.5 的浮点计算给出不同结果。

- **Louvain** · For a cap on final groups, set `max_clusters` and use `keep.raw = FALSE` inside `seurat.control` if you only need the final labels. This allows early filtering after accounting for singleton merging. 如果只看最终分群，可省去原始标签表，让算法提前排除归并单例后仍超限的结果。
- **Leiden** · MML implements the `leidenbase` modularity route (RBConfiguration). Positive graph entries become directed unit edges. Classical modularity is scored separately on the weighted graph without diagonal entries. MML 对应 `leidenbase` 的模块度路径。优化时将每个正值矩阵项视为有向单位边，另在去掉对角线的加权图上计算经典模块度。`igraph` and CPM are outside this model.

See `?EnumerateLouvain` for arguments and output tables. For long Simple runs, see `?MMLResume`. 参数和结果表详见 `?EnumerateLouvain`，Simple 断点接续详见 `?MMLResume`。

[Junbo Wang · 王俊博](mailto:1124315977@qq.com) · [Guobin Li · 李国斌](mailto:434471183@qq.com) · [Jianyou Liao · 廖建友](mailto:liaojy3@mail.sysu.edu.cn) · [GPL-3](inst/COPYING)

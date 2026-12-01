[English guide](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/blob/v0.3.1.9004-beta.4/README.md) · [简体中文使用说明](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/blob/v0.3.1.9004-beta.4/README.zh-CN.md)

## English

MML Beta 4 enumerates the final partitions reachable as Louvain resolution varies on a fixed SNN graph. The default Simple engine now shares an interface with an exact-arithmetic implementation of Seurat 5.5's original and multilevel-refined Louvain algorithms. With a fixed seed, the Seurat engine tracks changes in the winning random start, including exact ties at a single resolution. The partition table can be evaluated using classical modularity or a score of the researcher's choice.

- `max_clusters = 101` includes partitions with exactly 101 clusters. Set it to `Inf` for every cluster count. In Seurat mode the cap applies after singleton handling.
- Set `louvain_engine = "seurat"` and pass `seurat.control` to select the algorithm, restarts, seed and singleton handling. `r_max` sets the continuous search range. `resolution` adds queries at specific values. Seurat's second modularity function has domain `[0,1]`.
- On the 498-cell HESC graph, Simple retained 303 partitions across 312 intervals at the default cap and 975 partitions at `Inf`. The Seurat engine matched an independent exact reference at all 1,067 test resolutions. On a 50-cell PBMC graph it found 63 distinct raw partitions over `[0,5]`; cell memberships matched native Seurat at all 501 comparison points.

In a separate 108-query small-graph comparison with native double-precision Seurat, two queries differed in cell membership and three differed only in cluster numbering. The bundled Lean proof covers the Simple reference algorithm. The Windows R 4.6.x x64 binary was reinstalled and checked. The source passed `R CMD check`. [Validation records](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/tree/v0.3.1.9004-beta.4/validation)

## 简体中文

MML Beta 4 在固定的 SNN 图上枚举 Louvain 随分辨率变化可返回的最终划分。默认的 Simple 引擎和新增的 Seurat 5.5 精确算术引擎共用一个接口。新引擎支持原始 Louvain 和带多层细化的 Louvain。固定随机种子后，它会追踪不同随机启动的得分交点，包括仅在单个分辨率出现的平局。研究者可以用经典模块度或自选指标评价输出的划分。

- 默认上限 `max_clusters = 101` 包含恰好 101 群的方案，设为 `Inf` 可查看所有群数。Seurat 模式在单例处理完成后应用群数上限。
- 设置 `louvain_engine = "seurat"` 后，可在 `seurat.control` 中指定算法、启动次数、种子和单例处理。`r_max` 控制连续枚举的范围，`resolution` 可额外查询指定点。Seurat 第二种模块度函数的定义域是 `[0,1]`。
- 在 498 细胞 HESC 图上，Simple 在默认上限下保留 303 种划分、312 段区间，设为 `Inf` 时得到 975 种划分。Seurat 引擎在 1,067 个精确查询上全部与独立参考一致。在 50 细胞 PBMC 图上，`[0,5]` 内共有 63 种原始划分，501 个对照点的细胞归属均与原生 Seurat 一致。

另一组针对小图的 108 次原生双精度对照中，有 2 次细胞归属不同，3 次仅群编号不同。随包 Lean 证明覆盖 Simple 参考算法。Windows R 4.6.x x64 安装包已回装验证，源码通过 `R CMD check`。[验证记录](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/tree/v0.3.1.9004-beta.4/validation)

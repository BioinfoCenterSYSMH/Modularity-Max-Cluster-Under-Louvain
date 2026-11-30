[中文使用说明](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/blob/main/docs/releases/v0.3.1.9005-beta.5.zh-CN.md) · [English guide](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/blob/main/docs/releases/v0.3.1.9005-beta.5.en.md) · [Lean proof](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/tree/v0.3.1.9005-beta.5/lean/Leiden)

## 简体中文

Beta 5 在 MML 的 Seurat 模式下加入 **Leiden**。将 `seurat.control` 中的 `algorithm = 1L` 改为 `4L` 即可运行。新引擎实现 Seurat 5.5 默认的 leidenbase 0.1.36 RBConfiguration 路径的精确算术版本。默认对全部非负实数分辨率枚举，`resolution` 向量用于额外查询指定点。默认群数上限为 101，设为 `Inf` 可查看所有群数。

独立的 Lean 4 工程证明，在固定规则的 Leiden 模型中，枚举集恰好等于所有非负实数分辨率可达的原始划分，包含仅在单个临界值出现的结果。证明包括局部队列终止、群内细化、图收缩、端点判定和候选评分项的多项式计数上界。对 R/C++ 发行包另做了独立检验：26 组图和设置，2,402 次查询全部与精确参考逐项一致。原生双精度后端的 2,345 个可比结果中有 8 次细胞归属不同，其原因和输入均已记录。

## English

Beta 5 adds **Leiden** in Seurat mode. Change `seurat.control$algorithm` from `1L` to `4L` to use the exact-arithmetic version of the default Seurat 5.5 / leidenbase 0.1.36 RBConfiguration path. By default MML enumerates all nonnegative real resolutions. The optional `resolution` vector requests additional point lookups. The default cap of 101 clusters can be set to `Inf` to include every cluster count.

The standalone Lean 4 project proves that the enumerated raw partitions of the fixed-rule Leiden model are exactly those attainable at some nonnegative real resolution, including isolated endpoints. The proof treats queue termination, constrained refinement, contraction, endpoint decisions and a polynomial upper bound on candidate-score entries. The R/C++ binary was tested separately across 26 configurations. All 2,402 raw assignments matched the independent exact reference, including their cluster IDs. Eight of 2,345 comparable native-double results differed in cell membership. The validation records include those inputs and their causes.

```r
obj <- EnumerateLouvain(obj, graph = "RNA_snn", louvain_engine = "seurat",
    seurat.control = list(algorithm = 4L, resolution = c("1/2", "4/5")))
SeuratObject::Tool(obj, slot = "SUNLouvainPath")$queries
```

[Validation data and reproduction instructions · 验证与复现](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/tree/v0.3.1.9005-beta.5/validation/beta5)

**作者**　[王俊博](mailto:1124315977@qq.com)、[李国斌](mailto:434471183@qq.com)、[廖建友](mailto:liaojy3@mail.sysu.edu.cn)

**Authors**　[Junbo Wang](mailto:1124315977@qq.com), [Guobin Li](mailto:434471183@qq.com), and [Jianyou Liao](mailto:liaojy3@mail.sysu.edu.cn)

# MML Beta 5 可以精确枚举 Leiden 的分辨率路径

[English](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/blob/v0.3.1.9005-beta.5/README.md) · [下载安装包、源码和 Lean 证明](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/tag/v0.3.1.9005-beta.5)

在 Seurat 模式下，把 `seurat.control` 中的 `algorithm = 1L` 改为 **`algorithm = 4L`**，即可从 Louvain 切换到 Leiden。Beta 5 针对 Seurat 5.5 默认的 **leidenbase 0.1.36 / RBConfiguration**，固定 SNN、种子和其他参数，追踪分辨率变化时能够产生的每一种原始划分。经典模块度是可选评分，研究者也可以自行评价这些结果。

## 安装与运行

Windows x64、R 4.6.x 用户先下载发行版中的 `SUNLouvainPath_0.3.1.9005.zip`，在文件所在目录运行下例。所需 R 包为 Matrix、parallelly、Rcpp、SeuratObject、withr。使用源码包安装还需要 C++17 和 BH。示例中的 `obj` 是含有 `RNA_snn` 的 Seurat 对象。

```r
install.packages("SUNLouvainPath_0.3.1.9005.zip", repos = NULL, type = "win.binary")
library(SUNLouvainPath)

obj <- EnumerateLouvain(
  obj, graph = "RNA_snn", louvain_engine = "seurat",
  seurat.control = list(algorithm = 4L, resolution = c("1/2", "4/5"))
)
out <- SeuratObject::Tool(obj, slot = "SUNLouvainPath")
out$queries
out$raw$intervals
out$partitions
```

`resolution` 额外查询给定点。默认 `r_max = Inf` 枚举整个非负半轴，并包含单个临界点。默认 `max_clusters = 101` 用于单例处理后的最终结果，设为 `Inf` 可以保留所有群数。`out$raw` 提供单例处理和群数筛选之前的优化器结果。原有 Simple 引擎仍是默认选项，Seurat 模式下的 1 和 2 分别选择原始 Louvain 和带多层细化的 Louvain。[全部参数](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/blob/v0.3.1.9005-beta.5/SUNLouvainPath/README.md#简体中文)

## 哪张图用于 Leiden 分群

用 `obj <- VerifyLouvainExample("ten_cells")` 构造包内 10 细胞示例后，运行上面的代码，在整个非负分辨率范围共得到 7 种最终划分。指定的两个查询中，`1/2` 对应 2 群，`4/5` 对应 3 群。[查询结果](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/blob/v0.3.1.9005-beta.5/validation/beta5/leiden-ten-cells.tsv)

Seurat 5.5 默认把 SNN 交给 leidenbase 时，每个正矩阵元素对应一条单位有向边，包括正对角元素形成的自环。优化器使用这张图，单例处理和经典模块度评分使用原始带权 SNN 的非对角边。固定种子决定访问顺序，小于 1 的种子按 1 运行。每次运行执行 `n.iter` 个外层迭代。`igraph` 后端和 CPM 目标具有独立的算法语义，本版本支持上述默认路径。

## Lean 证明与实现对应的范围

在形式化的 Leiden 模型中，固定有限图、初始划分、访问与平局规则、随机初态和迭代次数。对任意原始划分 `P`，**`P` 属于枚举结果，当且仅当存在非负实数分辨率，使该模型返回 `P`**。关键在于移动候选的质量差是分辨率的一次函数。证明处理主移动的严格改进门槛、群内细化的平局、图的收缩，以及临界点和右侧开区间。[Lean 主定理与独立构建说明](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/tree/v0.3.1.9005-beta.5/lean/Leiden)

Lean 核验的是精确数学模型。R/C++ 实现另用原生优化器控制流程和独立的有理数固定点计算进行交叉核验。MML 同时定义了 `r = 0` 的结果；原生 leidenbase 接口要求正分辨率。对两细胞无自环单边图，合并增益为 `2 − r`，临界值恰好为 `2 − 10/2^52`。临界点上两个细胞分开，左侧合并。[端点回归测试](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/blob/v0.3.1.9005-beta.5/SUNLouvainPath/tests/leiden-path.R)

固定外层迭代次数时，Lean 给出的保守上界为 `O(n^21)`，其中 `n` 是细胞数，计数对象是形式化扫描检查的候选评分项。这是模型的最坏情况运算计数。[具体不等式](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/blob/v0.3.1.9005-beta.5/lean/Leiden/LeidenCost.lean)

用发布版 Windows 安装包在 26 组图与设置上核对，**2,402 / 2,402** 个精确查询与独立参考的原始群编号逐项一致。原生双精度后端返回了 2,345 个结果，其中 8 次细胞归属不同。4 次可由输入分辨率转成双精度解释，另 4 次即便采用相同的双精度输入，优化器的中间运算仍产生差异。原生接口还拒绝了 31 次单细胞查询，MML 在这些点返回唯一的划分。[验证与复现记录](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/blob/v0.3.1.9005-beta.5/validation/beta5/leiden-verification.md)

王俊博、廖建友共同开发 MML，开发过程中使用 GPT-6.2 Astra 辅助。两位作者对报告的结果共同负责。论文正在写作中，引用前请联系作者。[王俊博](mailto:1124315977@qq.com) · [廖建友](mailto:liaojy3@mail.sysu.edu.cn)

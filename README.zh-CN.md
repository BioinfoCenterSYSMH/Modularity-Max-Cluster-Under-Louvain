# MML Beta 10 · 精确枚举 Louvain 与 Leiden 的分辨率路径

[English](README.md) · 简体中文

**推荐下载 Beta 10 预发布版，R 包版本为 `SUNLouvainPath` 0.3.1.9010。** 本版修复了自动转换边权时的两处精度问题，也加快了默认的 Simple Louvain 枚举。在同一张 1,000 细胞图上穷举完整路径，Beta 5 历史单次耗时为 215.05 秒，Beta 10 三次中位耗时为 12.58 秒。[Windows 安装包](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/download/v0.3.1.9010-beta.10/SUNLouvainPath_0.3.1.9010.zip) · [R 源码包](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/download/v0.3.1.9010-beta.10/SUNLouvainPath_0.3.1.9010.tar.gz) · [预发布页面与校验值](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/tag/v0.3.1.9010-beta.10)

给定一张 Seurat 共享近邻图（SNN），固定算法及其设置后，MML 枚举只改变分辨率时能得到的各个划分。结果列出精确区间边界，包括仅在一个分辨率上出现的划分。评分表给出每种保留划分的经典 Newman–Girvan 模块度，并标记所有并列最高分。[软件用法与引擎说明](SUNLouvainPath/README.md#简体中文)

## 安装与运行

从上方下载一个安装包，在下载目录中启动 R。Windows x64 二进制包由 R 4.6.0 构建。如果缺少运行依赖，请先安装。

```r
install.packages(c("Matrix", "parallelly", "Rcpp", "SeuratObject", "withr"))
install.packages("SUNLouvainPath_0.3.1.9010.zip", repos = NULL, type = "win.binary")
```

从源码安装需要 R 4.2 或更高版本、支持 C++17 的编译器以及与 R 版本兼容的依赖包。Windows 上请使用与 R 版本匹配的 Rtools。先安装上面列出的运行依赖，再执行以下两行。

```r
install.packages("BH")
install.packages("SUNLouvainPath_0.3.1.9010.tar.gz", repos = NULL, type = "source")
```

可先用内置的十细胞示例检查安装。分析自己的 Seurat 对象时，传入其中的 SNN 图名。下例的 `20L` 是建图时使用的近邻数，不知道时可省略 `k`。

```r
library(SUNLouvainPath)
ten <- VerifyLouvainExample("ten_cells")

obj <- EnumerateLouvain(obj, graph = "RNA_snn", k = 20L)
out <- SeuratObject::Tool(obj, slot = "SUNLouvainPath")
head(out$intervals)
out$recommendation
out$settings$auto_weights
```

默认的 Simple 引擎保留最多含 101 个群的划分。设置 `max_clusters = Inf, r_max = Inf` 可枚举整个非负分辨率范围内的所有群数。若要用精确算术沿用 Seurat 5.5 流程，设置 `louvain_engine = "seurat"`，并在 `seurat.control` 中选 `algorithm = 1`（Louvain）、`2`（带多层细化的 Louvain）或 `4`（默认的 RBConfiguration Leiden 路线）。软件说明给出了示例，也列出了临界点处与原生浮点实现的差异。[引擎说明](SUNLouvainPath/README.md#seurat-55-louvain)

## Beta 10 改动

如果某条非对角边权大于 1，程序会用同一个最大值缩放全图的非对角边权。Beta 10 用原始边权和缩放系数的精确比值判断它位于 Jaccard 表中点的哪一侧。需要自动选择近似表时，程序精确比较各候选表的最大绝对误差。两个表项等距时取较小的共享数，两张表的误差相同时取较小的 `k`。实际选表和误差见 `out$settings$auto_weights`。[精度验证](validation/projection-oracle.txt)

在冻结的 1,000 细胞图上，Beta 9 与 Beta 10 各交错运行三次，中位耗时从 15.00 秒降到 12.58 秒，减少 16.1%。连同中间版本，九次运行得到的 2,796 种划分、2,882 段区间、端点归属、模块度和并列推荐均与冻结结果一致。主要加速来自评分步骤对紧凑邻接表的复用。[基准条件与历史计时](validation/README.md)

## 证明与验证

固定 Jaccard 字典上限 `K` 后，Lean 证明了编码图上确定性 Simple 参考枚举器的完备性，并给出 `C(K)n^14` 次算术操作的上界。独立的 Leiden 模型在外层迭代次数固定时，候选评分条目数为 `O(n^21)`。生产 R/C++ 包通过回归测试、精确选表对照和内置示例核验。[下载 Lean 证明包](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/download/v0.3.1.9010-beta.10/MML_Beta10_Lean.zip) · [编译证明](proofs/README.md) · [核验记录](validation/README.md)

[查看本版源码](SUNLouvainPath/) · [历次 Beta 发布归档](archive/beta-releases/README.md)

## English

MML Beta 1 is available for testing. The R package is `SUNLouvainPath` version `0.3.1.9001`. [MML v0.3.0](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/tag/v0.3.0) remains the stable release.

MML enumerates the final partitions of its deterministic Louvain algorithm across all nonnegative resolutions, including partitions that occur at a single endpoint. Researchers can apply their own scoring criteria to the resulting partitions. The package includes classical modularity as one scoring option.

This beta detects connected components, computes exact paths for independent pairs and the all-singleton tail, and reuses certified decisions across adjacent resolutions. The Seurat interface, parallel controls and four result tables are compatible with v0.3.0. The new `settings$search_plan` records the route taken, component sizes, edge count and exact start of the singleton tail.

On the 498-cell HESC example, beta and v0.3.0 returned the same **975 partitions and 992 resolution intervals**, including identical cell memberships, exact endpoints, scores and recommendations. One single-thread run from the same SNN took 11.59 seconds with beta and 52.82 seconds with v0.3.0. The installed Windows binary passed 34 cross-version comparisons. The source passed `R CMD check --no-manual --no-build-vignettes` on Windows x64 with R 4.6.0.

The assets include the Windows x64 binary for R 4.6.x, the R source package, SHA-256 checksums and the Lean proof for the mathematical reference algorithm. The new beta implementation was validated by differential tests.

## 简体中文

MML Beta 1 供试用，R 包名为 `SUNLouvainPath`，版本号为 `0.3.1.9001`。正式版仍为 [MML v0.3.0](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/tag/v0.3.0)。

MML 穷举仅改变分辨率时确定性 Louvain 可返回的所有划分，包括仅在单个端点出现的划分。研究者可自行选择分群评价指标，包内提供经典模块度评分。此版本自动识别连通分量，直接求出独立细胞对的分群和全单点末段，并复用相邻分辨率之间已确认的计算。原有 Seurat 接口、并行参数和四张结果表可继续使用，新增的 `settings$search_plan` 记录本图的计算路径。

在 HESC 的 498 个细胞上，beta 和正式版得到相同的 **975 种划分、992 段分辨率区间**。逐细胞标签、精确端点与归属、分数和推荐结果均一致。从同一张已建 SNN 起计，本机单线程各运行一次，beta 为 11.59 秒，正式版为 52.82 秒。Windows 安装包通过 34 组跨版本对照，源码包通过上述 R 包检查。

附件提供 Windows 安装包、R 源码包、SHA-256 清单及数学参考算法的 Lean 证明。新增实现经过差分测试。

## Install and verify · 安装与核验

Download `SUNLouvainPath_0.3.1.9001.zip` into the working directory and run the following in a fresh Windows R 4.6.x session. 在 Windows 的新 R 会话中，将安装包放在当前工作目录后，可在独立测试库中安装并验证两个示例。

```r
beta_lib <- file.path(getwd(), "mml-beta-library")
dir.create(beta_lib, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(beta_lib, .libPaths()))
install.packages("SUNLouvainPath_0.3.1.9001.zip",
                 lib = beta_lib, repos = NULL, type = "win.binary")
library(SUNLouvainPath, lib.loc = beta_lib)
ten <- VerifyLouvainExample("ten_cells")
hesc <- VerifyLouvainExample("hesc")
```

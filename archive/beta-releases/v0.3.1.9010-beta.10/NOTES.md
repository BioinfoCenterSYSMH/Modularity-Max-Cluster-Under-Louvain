## Python packages · Python 安装包

Python 3.10+ can use the same compiled Beta 10 kernels directly with SciPy and AnnData, independently of R. The Windows and Linux wheels include the native worker. The two public examples reproduce 12 and 975 partitions, and the frozen 1,000-cell graph reproduces all 2,796 partitions and 2,882 intervals. Python 版可直接分析 SciPy 或 AnnData 中的 SNN，无需安装 R；10 细胞、HESC 和冻结的 1,000 细胞结果均与 R 版一致。

[Windows x64](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/download/v0.3.1.9010-beta.10/mml_clustering-0.3.1b10-py3-none-win_amd64.whl) · [Linux x86-64, glibc 2.28+](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/download/v0.3.1.9010-beta.10/mml_clustering-0.3.1b10-py3-none-manylinux_2_28_x86_64.whl) · [Python source · 源码](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/download/v0.3.1.9010-beta.10/mml_clustering-0.3.1b10.tar.gz) · [SHA-256](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/download/v0.3.1.9010-beta.10/PYTHON-SHA256SUMS) · [English](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/blob/f018525dac1ee6593552a760bcc6250f55e450e9/python/README.md) · [简体中文](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/blob/f018525dac1ee6593552a760bcc6250f55e450e9/python/README.zh-CN.md)

## MML Beta 10 is recommended for new analyses

[Windows package for R 4.6.x (x64)](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/download/v0.3.1.9010-beta.10/SUNLouvainPath_0.3.1.9010.zip) · [R source package](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/download/v0.3.1.9010-beta.10/SUNLouvainPath_0.3.1.9010.tar.gz) · [English guide](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/blob/v0.3.1.9010-beta.10/README.md) · [简体中文说明](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/blob/v0.3.1.9010-beta.10/README.zh-CN.md)

This prerelease combines faster full-path enumeration in the Simple Louvain engine with two accuracy fixes. When weights require rescaling, exact comparisons resolve which Jaccard fraction is nearest at a midpoint. When MML chooses an approximate table automatically, it compares the largest edge-weight error in each candidate table exactly. The Simple engine also reuses work across resolution branches and contracted graphs, reduces intersection calculations and speeds up classical modularity scoring.

On one frozen 1,000-cell healthy fibroblast SNN with four workers, full enumeration took **215.05 seconds in the original Beta 5 run** and **12.58 seconds in Beta 10** (median of three). The same-round Beta 9 median was 15.00 seconds. All 2,796 partitions, 2,882 intervals, exact endpoints, modularity scores and recommendations agreed. Both `r_max = Inf` and `max_clusters = Inf` were used.

The Lean proof covers complete enumeration of the projected graph for the fixed deterministic Simple reference algorithm and its polynomial arithmetic-operation bound. The distribution also includes the Leiden proof project, the R package tests and the ten-cell and HESC examples. [Lean proofs](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/download/v0.3.1.9010-beta.10/MML_Beta10_Lean.zip) · [Validation and timings](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/tree/v0.3.1.9010-beta.10/validation) · [SHA-256](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/download/v0.3.1.9010-beta.10/SHA256SUMS)

## 新分析推荐下载 MML Beta 10

这个预发行版加快了 Simple Louvain 的全分辨率枚举，并修复了自动转换边权的两处精度问题。归一化后的边权接近两个 Jaccard 分数的中点时，程序用精确比较选最近的分数；自动选表时，程序也用精确比较选出全图最大误差最小的表。

在同一张 1,000 个健康成纤维细胞的图上，使用 4 个工作进程穷举全部分辨率与群数，Beta 5 的原始记录为 **215.05 秒**，Beta 10 三次运行的中位数为 **12.58 秒**，同批 Beta 9 为 15.00 秒。三者得到相同的 2,796 种划分、2,882 个区间、精确端点、经典模块度和推荐方案。

Lean 证明覆盖投影图上的确定性 Simple 参考算法，给出无遗漏枚举及多项式算术操作上界。证明包同时收录 Leiden 证明；R 包内置 10 细胞和 HESC 验证示例。[历史 Beta 归档 · Historical beta downloads](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/blob/v0.3.1.9010-beta.10/archive/beta-releases/README.md) · [正式版 v0.3.0 · Stable release](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/tag/v0.3.0)
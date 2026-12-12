# MML 待更新源码

[English](README.md) · **简体中文**

## Seurat Louvain 按最终群数筛选 · MML 0.3.1.9079（R 包）

可直接搜索全部非负分辨率，按单例归并后的群数筛选。只需要最终结果时，精简模式还可跳过已证明整段超限的区间。[安装包、证明与实测结果](9079/README.zh-CN.md)

## Seurat Louvain 测试版 · MML 0.3.1.9078（R 包）

新版会复用一段分辨率内已确定的选择，加快 Seurat 的两种 Louvain 算法。与 9077.1 的对照记录包含逐细胞归属、精确区间端点、耗时和内存。[安装、实测结果与下载](9078/README.zh-CN.md)

## 最新 Beta · MML 0.3.1.9077.1（R 包）

[Windows 安装包，适用 R 4.6（.zip）](https://raw.githubusercontent.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/c6306e2e252646c1c84a06c15699351dbc1cf444/pending/9077.1/downloads/MML_0.3.1.9077.1.zip) · [R 源码包（.tar.gz）](https://raw.githubusercontent.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/c6306e2e252646c1c84a06c15699351dbc1cf444/pending/9077.1/downloads/MML_0.3.1.9077.1.tar.gz) · [断点续跑说明](9077.1/README.zh-CN.md) · [Linux 线程设置](9077.1-glibc/README.zh-CN.md)

使用 Simple Louvain 时，可以保存已完成的分辨率区间，中断后继续运行，也可以在恢复时更改线程数。

### 历史版本与项目资料

**[工程候选版 MML 0.3.1.9074](9074/README.zh-CN.md)**

**[工程候选版 MML 0.3.1.9072](9072/README.zh-CN.md)**

**[工程候选版 MML 0.3.1.9070](9070/README.zh-CN.md)**

**[工程候选版 MML 0.3.1.9068](9068/README.zh-CN.md)**

**[工程候选版 MML 0.3.1.9066](9066/README.zh-CN.md)**

**[工程候选版 MML 0.3.1.9064](9064/README.zh-CN.md)**

**[工程候选版 MML 0.3.1.9062](9062/README.zh-CN.md)**

**[工程候选版 MML 0.3.1.9060](9060/README.zh-CN.md)**

**[MML 0.3.1.9058 工程版更新](9058/README.zh-CN.md)** · 源码、安装方法及 Özel 上与 9052 的耗时对照。

**[最新工程候选版 MML 0.3.1.9052](9052/README.zh-CN.md)** · 源码、安装方法及 Özel 验证结果。

本分支提供四套可审阅的源码。使用 R 做新的分析时，可从 [MML 常规版 0.3.1.9047](MML/) 开始。仓库原有源码、Lean 证明和历史发布均保留。

| 源码 | 适用场景 |
| --- | --- |
| [MML 0.3.1.9047](MML/) | 面向 Seurat 的常规 R 包。Simple 引擎把一个细胞的邻居连续存放，多条边可以共用同一个精确权重。 |
| [MML 0.3.1.9048](MML-engineering/) | R 工程版，沿用同一项紧凑存图改进，并提供研究耗时和内存所需的计数。 |
| [Python 紧凑版](python-compact/) | 从 Python 调用 Simple Louvain。基于 9044 原生接口，带紧凑存图实现和十细胞示例。 |
| [Python 进度条原型](python-progress/) | 独立的 9044 Simple 实现，可在枚举时显示已算完的初始分辨率区间数以及局部分支的进展。 |

切换到本分支后，从仓库根目录运行 `R CMD INSTALL pending/MML` 即可安装常规版。工程版使用同一个 R 包名，如需同时保留两版，可安装到不同 R 库。各 Python 目录均附源码构建说明和示例。

### 已验证的结果

- 两个候选 R 包均通过 `R CMD check`。分别以 1 和 16 个原生工作线程重算 1,000 细胞全域，都复现了 2,796 种划分、2,882 段区间。逐细胞归属、精确端点及开闭、模块度和推荐结果均与冻结参考一致。
- 从本分支的两套 R 源码分别安装后，十细胞示例均复现了 12 种划分和 12 段区间，498 细胞 HESC 示例均复现了 975 种划分和 992 段区间。
- 在 44,256 细胞的 Özel 图上，16 个工作线程完整计算 `[0, 0.5]`，9044 与 9048 各跑两次，平均耗时分别为 45.93 秒和 22.32 秒，四张结果表完全一致。另用单线程比较相同分支，首个末端之后连续处理 192 个末端的时间分别为 49.065 秒和 49.059 秒。这几组测量中，最大的收益来自准备工作。
- Python 紧凑版复现了 1,000 细胞全域和 Özel 两个完整窗口。进度条原型另以 4 个工作线程复现了 1,000 细胞全域。进度条统计已经算完的初始区间，各区间所需时间不同。

验收所用 R 源码归档的 SHA-256 如下。本分支提供可编辑源码，省略打包过程生成的元数据。

- 9047：`c47238ddb2492fca54dff27c47e2a2b20c8b80af82e754b03a9f38ca269f8703`
- 9048：`fcda6fb3b936fb109aef0a9a391f0541431f95ed55db5ec6e431ddc01ba5b598`

R 包内的 README 保留了 9014 的历史说明，工程监测器的 README 保留了 9016 的说明。各包的 DESCRIPTION 记录本次版本号，待更新版本的使用方法见本页。

- [0.3.1.9075 · 实验性终态割证书](9075/README.zh-CN.md)

- [0.3.1.9076 · 精确搜索范围覆盖与剩余时间预测](9076/README.zh-CN.md)

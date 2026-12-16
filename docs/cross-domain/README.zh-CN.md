# Digits 与 UCI HAR 的分辨率采样

[English](README.md) · [MML 首页](../../README.zh-CN.md) · [覆盖率表](coverage.csv) · [选择结果](selection.csv)

本研究在两组数据上比较了均匀网格采样、自适应采样与 Simple Louvain 全路径枚举。实验使用 [Digits](https://scikit-learn.org/stable/modules/generated/sklearn.datasets.load_digits.html) 的 1,797 张手写数字图像，以及 [UCI HAR](https://archive.ics.uci.edu/dataset/240/human+activity+recognition+using+smartphones) 官方测试集中 9 名参与者的 2,947 个手机传感器时间窗。两组数据分别构建近邻数为 20 的 Jaccard 共享近邻图。各组内的图和节点访问顺序均固定。

## 闭区间 [0, 6] 内的搜索覆盖率

下表统计各方法找到的不同分群方案数，不限群数。均匀网格包含区间两个端点。自适应采样从 0 至 6 的七个整数点开始，每次从两端分群结果不同的区间中选出最宽的一个，在其中点取样。

| 搜索方法 | 取点数 | Digits | UCI HAR |
| --- | ---: | ---: | ---: |
| 均匀网格，步长 0.1 | 61 | 50 | 61 |
| 自适应采样 | 61 | 48 | 59 |
| 均匀网格，步长 0.01 | 601 | 96 | 283 |
| 自适应采样 | 601 | 101 | 301 |
| 区间内完整枚举 | — | **102** | **394** |

网格步长从 0.1 缩小至 0.01 后，Digits 和 HAR 分别多找到 46 种和 222 种分群方案，仍分别遗漏 6 种和 111 种。将候选范围限定为该区间内的 2 至 101 群方案后，两种采样方法在取点数为 601 时均找到了经典模块度、平均轮廓系数和 Davies–Bouldin 指数各自的最优解。

## 全分辨率路径上的方案选择

在所有非负分辨率上，Digits 和 HAR 分别有 4,096 种和 7,612 种分群方案。其中，群数在 2 至 101 之间的方案分别有 587 种和 1,048 种。选定方案后，采用调整兰德指数（ARI）衡量分群结果与参考标签的一致性。

![分群方案覆盖率、参考标签一致性、人体活动构成及近邻数的影响](overview.svg)

**图 1**　（a）闭区间 [0, 6] 内找到的方案比例和遗漏的方案数。（b）四种标准在全路径上选出的方案与参考标签的 ARI，空心符号表示候选方案中的最高 ARI。（c）在平均轮廓系数选定的方案中，HAR 每类活动的时间窗分入两个群的比例。（d）近邻数分别为 10、20 和 30 时可达到的最高 ARI。

在 HAR 上，平均轮廓系数选出的两个群主要区分了行走和静止姿势。该方案与六类活动标签的 ARI 为 0.3306，经典模块度选出的 14 群方案为 0.5676。这些数值反映了同一批样本内的标签一致性。

## 数据来源与实验复现

V2 实验使用随实验代码一同存档的 Simple Louvain 紧凑版实现。

[完整英文报告](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/blob/2be95096b9f7df3f5ee70e468c0753d0891918b0/experiments/cross_domain/v2/README.md) · [实验方法与代码](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/tree/2be95096b9f7df3f5ee70e468c0753d0891918b0/experiments/cross_domain/v2) · [作图数据](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/tree/2be95096b9f7df3f5ee70e468c0753d0891918b0/experiments/cross_domain/v2/results/figure_source_data) · [验证记录](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/blob/2be95096b9f7df3f5ee70e468c0753d0891918b0/experiments/cross_domain/v2/VALIDATION.md)

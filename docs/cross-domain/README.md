# Digits and UCI HAR · 手写数字与人体活动

[MML](../../README.md) · [中文主页](../../README.zh-CN.md) · [Coverage · 搜索覆盖率](coverage.csv) · [Selection · 方案评分](selection.csv)

**What does a finer grid recover?** We ran Simple Louvain on 1,797 handwritten digit images and, separately, 2,947 smartphone sensor windows from the nine participants in the UCI HAR test set. For each dataset we fixed the Jaccard shared nearest neighbor graph (`k = 20`) and visit order. Each entry counts distinct clusterings over the same closed range [0, 6], with all cluster counts allowed.

**步长缩小十倍，能多找到多少种分法？** 我们分别用 1,797 张手写数字图片和 UCI HAR 测试集中 9 位参与者的 2,947 个手机传感器时间窗建图。每组实验都固定 Jaccard 共享近邻图（`k = 20`）和访问顺序，用 Simple Louvain 分群。下表统计闭区间 [0, 6] 内不同的分群方案数，不限群数。

| Search · 搜索方式 | Queries · 取点数 | Digits | UCI HAR |
| --- | ---: | ---: | ---: |
| Grid · 步长 0.1 | 61 | 50 | 61 |
| Adaptive · 自适应 | 61 | 48 | 59 |
| Grid · 步长 0.01 | 601 | 96 | 283 |
| Adaptive · 自适应 | 601 | 101 | 301 |
| MML · 区间内所有分辨率 | — | **102** | **394** |

Reducing the grid step from 0.1 to 0.01 recovered 46 more clusterings on Digits and 222 more on HAR. It still missed 6 and 111, respectively. The adaptive search repeatedly bisected the widest interval whose endpoints gave different clusterings. Both 601-query searches found the best modularity, silhouette and Davies–Bouldin scores in this range among solutions with 2–101 clusters.

步长从 0.1 缩小到 0.01 后，Digits 多找到了 46 种分法，HAR 多找到了 222 种，仍分别漏掉 6 种和 111 种。自适应搜索每次选取两端分群结果不同的最宽区间，在中点再试一次。如果只考虑 2 至 101 群的方案，两种取 601 个点的搜索都找到了区间内经典模块度、轮廓系数和 Davies–Bouldin 指数各自的最优解。

![Coverage, agreement with labels, activity composition and sensitivity to the neighbor count · 覆盖率、标签一致性、活动构成和近邻数的影响](overview.svg)

**How to read the figure.** Panel **a** shows the percentage found and the number missed. Across all nonnegative resolutions, MML found 4,096 Digits and 7,612 HAR clusterings. Panel **b** compares four ways to select among those with 2–101 clusters. We used labels only after selection to measure agreement by the adjusted Rand index (ARI). On HAR, silhouette favored two groups that largely separated walking from stationary activities (**c**). The highest attainable ARI depends on the neighbor count (**d**).

**读图。** 图 **a** 各列给出找到的比例和漏掉的方案数。将范围扩展到所有非负分辨率，MML 在 Digits 和 HAR 上分别找到 4,096 和 7,612 种分法。图 **b** 比较了四种从中筛选 2 至 101 群方案的办法。选定方案后，才用调整兰德指数（ARI）衡量它和已有标签的一致性。在 HAR 上，轮廓系数选出的两群大致区分了走动和静止状态（**c**）。改变近邻数，能达到的最高 ARI 也会变化（**d**）。

## Sources · 数据与复现

These results use the compact Simple Louvain implementation archived with the V2 experiments. · 本页结果来自 V2 实验存档中的 Simple Louvain 紧凑版实现。

[Digits](https://scikit-learn.org/stable/modules/generated/sklearn.datasets.load_digits.html) · [UCI HAR](https://archive.ics.uci.edu/dataset/240/human+activity+recognition+using+smartphones) · [Figure data · 作图数据](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/tree/fd5785f388fa3a618cfd72321fe0d2d4fdeb34e2/experiments/cross_domain/v2/results/figure_source_data) · [V2 methods and code · 实验方法与代码](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/tree/fd5785f388fa3a618cfd72321fe0d2d4fdeb34e2/experiments/cross_domain/v2) · [中文报告](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/blob/fd5785f388fa3a618cfd72321fe0d2d4fdeb34e2/experiments/cross_domain/v2/REPORT_CN.md)

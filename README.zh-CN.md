# MML

**不用设定扫描步长，也能找全不同分辨率下的分群方案。**

[English](README.md) · **简体中文**　|　[R 入门](docs/examples/r.zh-CN.md) · [Python 入门](docs/examples/python.zh-CN.md) · [数学证明与运行时间](#数学证明与运行时间) · [下载](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/latest)

## 做单细胞分析时，你也在反复调分辨率吗？

根据标志基因，你怀疑一小群细胞属于同一个亚型。用 Seurat 依次试了 `0.1、0.2、0.3、…、1`，前一个分辨率把它们并进了大群，后一个又把它们拆散了。**中间是不是漏掉了更合适的分群？**

改用 `0.05、0.10、0.15、…、1`，计算次数翻了一倍。步长要缩小到多少才够？还有，为什么要停在 1？

以 MML 自带的人胚胎干细胞分化数据为例，里面有 **498 个细胞**。固定同一张共享近邻图（SNN）和同一种 Simple Louvain 算法，只改变分辨率。

| 尝试的分辨率 | 找到的不同分群方案 |
| --- | ---: |
| 0.1、0.2、…、1 | 1 种 |
| 0.05、0.10、…、1 | 2 种 |
| 0 到 1 之间的所有分辨率，含两端 | **6 种** |
| 所有非负分辨率，不限群数 | **975 种** |

前两种做法都漏掉了在 `0.012` 附近出现的一种五群方案。与九类参考标签最吻合的方案则出现在 `2.9` 附近。[复现这组比较](docs/grid.zh-CN.md)

## 先列出所有候选方案，再挑选

**MML 能列出选定算法在不同分辨率下可能得到的每一种分群。** 输入的是 Seurat 的 `FindClusters()` 使用的 SNN 图。固定图、细胞顺序、算法设置和随机种子，MML 就能告诉你每个细胞分到了哪一群，以及在哪些分辨率下会得到这个方案。即使某个方案只出现于一个点，也会列出来。

对于近邻数固定的 Jaccard SNN 图，只要满足[证明中的条件](#数学证明与运行时间)，**MML 就能在多项式时间内穷举 Simple Louvain 在所有非负分辨率下的分群结果。** MML 默认只保留不超过 101 群的方案。上例放开了这个上限，得到全部 975 种方案。两份教程都演示了具体做法。

接下来，根据生物学问题选择评分方法。MML 已为每个方案算好**经典模块度**。你也可以用每个细胞的分群标签，在选定的低维空间计算轮廓系数或 Dunn 指数，结合表达计数计算 CDI，或根据标志基因在群间的差异设计评分。先确认指标是越大越好还是越小越好，再检查排名靠前的方案。

在上面的干细胞示例中，模块度最高的方案有 **8 群**，与参考标签最吻合的方案有 **9 群**。[比较得分和细胞归属](docs/hesc/methods.zh-CN.md)

| P6 · 8 群 | P8 · 9 群 |
| --- | --- |
| ![P6 的第 7 群有 83 个蓝色细胞](docs/hesc/seurat-p6.png) | ![P8 把其中 20 个细胞分入橙色的第 9 群](docs/hesc/seurat-p8.png) |

**UMAP 图**中每个点代表一个细胞，横纵轴是两个 UMAP 坐标，颜色代表群号。看左上角，P6 的第 7 群有 83 个细胞。换成 P8 后，63 个仍为蓝色，20 个变成橙色的第 9 群。其余各群的成员都没变。

<a id="r"></a>
<a id="python"></a>

## 用同一批细胞试一试

选你熟悉的语言。两份教程各自从安装开始，用同一张图重现上面的结果。

| 使用环境 | 从读入数据到画图 | 按自己的指标选方案 | 完整脚本 |
| --- | --- | --- | --- |
| R · Seurat | [跟着 R 教程做](docs/examples/r.zh-CN.md) | [clusterCrit 和轮廓系数](docs/examples/r.zh-CN.md#geometry) | [R 脚本](docs/examples/first-run.R) |
| Python · Scanpy | [跟着 Python 教程做](docs/examples/python.zh-CN.md) | [scikit-learn](docs/examples/python.zh-CN.md#geometry) | [Python 脚本](docs/examples/first-run.py) |

两份教程还介绍如何限制分辨率和群数、使用 Seurat Louvain 或 Leiden，以及换成自己的数据。

## 数学证明与运行时间

**分辨率连续变化，为什么有限次计算就能找全？** 一个细胞在两个群之间做选择时，每个群的得分都可以画成一条随分辨率变化的直线。两条线相交时，细胞的选择就可能改变。MML 分别检查交点和两侧的区间。以这 498 个细胞为例，五群方案 P3 只在大约 0.01076 到 0.01486 之间出现。步长为 0.05 的网格跳过了整个区间。[查看区间端点](docs/grid.zh-CN.md)

追踪得分交点的思路受 [Gupta 和 Roughgarden 关于单参数贪心算法的研究](https://doi.org/10.1137/15M1050276)启发。针对 Louvain，我们证明了可能出现的交点数和相邻交点间的计算量，都有关于细胞数的多项式上界。[前人的工作与 MML 的证明](docs/MATHEMATICAL_PROOF.md#related-work)

证明要求 Jaccard SNN 图的近邻数固定、总边权为正，并固定决定访问顺序、移动和打破平局的规则。对 Seurat Louvain，还要固定随机种子、启动次数和迭代上限。在 Seurat Louvain 模式下，默认模块度函数覆盖 $0 \le r < \infty$，第二种模块度函数的搜索范围为 $[0,1]$。

[Simple Louvain 数学证明](docs/MATHEMATICAL_PROOF.md) · [Seurat Louvain 中文证明](docs/seurat/POLYNOMIAL.zh-CN.md) · [Lean 证明与 Leiden 模型](proofs/README.md)

![四种搜索设置下，MML 处理 1,000 到 40,000 个成纤维细胞的用时](docs/benchmarks/runtime.zh-CN.png)

**设上限能节省多少时间？** 以 40,000 个细胞为例，全范围、不限群数平均需要 **5 小时 40 分钟**。保留最多 101 群的方案后，平均用时降至 **1 小时 6 分钟**。如果只搜索到分辨率 1，平均用时为 **2 分 31 秒**，但只在 1 以上出现的分群也就不在结果中了。

计时采用 MML 的 Simple Louvain 引擎和 8 个工作线程。每种规模使用取自[成纤维细胞图谱](https://doi.org/10.1038/s41586-021-03549-5)的 5 张 SNN 图，从图载入后开始计时。点为均值，误差线表示上下各一个标准差，横纵轴均为对数刻度。[计时数据与设置](docs/benchmarks/README.md)

## 参考文献

- 经典模块度 · [Newman & Girvan (2004)](https://doi.org/10.1103/PhysRevE.69.026113)
- 分辨率参数 · [Reichardt & Bornholdt (2006)](https://doi.org/10.1103/PhysRevE.74.016110)
- Louvain 算法 · [Blondel et al. (2008)](https://doi.org/10.1088/1742-5468/2008/10/P10008)
- 单参数贪心算法 · [Gupta & Roughgarden (2017)](https://doi.org/10.1137/15M1050276)
- Leiden 算法 · [Traag et al. (2019)](https://doi.org/10.1038/s41598-019-41695-z)

## 作者

[王俊博（Junbo Wang）](mailto:1124315977@qq.com) · [李国斌（Guobin Li）](mailto:434471183@qq.com) · [廖建友（Jianyou Liao）](mailto:liaojy3@mail.sysu.edu.cn)

三位作者对报告的结果共同负责。论文正在撰写中，引用本项工作前请联系作者。

[提问与反馈](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/issues) · [仓库许可证](LICENSE) · [R 包许可证](MML/inst/COPYING) · [Python 包许可证](python/COPYING)

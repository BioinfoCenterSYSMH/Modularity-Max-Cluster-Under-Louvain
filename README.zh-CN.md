# MML

**分辨率不用一个个试，MML 可以一次列出不同分辨率下的所有分群方案。**

[项目主页](https://bioinfocentersysmh.github.io/Modularity-Max-Cluster-Under-Louvain/index.zh-CN.html) · [bioRxiv 预印本](https://doi.org/10.64898/2026.12.13.773765)

[English](README.md) · **简体中文**　|　[R 入门](docs/examples/r.zh-CN.md) · [Python 入门](docs/examples/python.zh-CN.md) · [数学证明与运行时间](#数学证明与运行时间) · [下载](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/latest)

**验证安装。** 任选 [R](docs/examples/r.zh-CN.md#install) 或 [Python](docs/examples/python.zh-CN.md#install)，装好 MML 及其依赖，再运行[主页中对应语言的内置示例](https://bioinfocentersysmh.github.io/Modularity-Max-Cluster-Under-Louvain/index.zh-CN.html#code)。应得到 **975 种分群、992 个区间**。这一步可以离线运行，无需另装 Scanpy 或完整的 Seurat 包。

**复现两张图。** 使用 Seurat 请看 [R 运行步骤](docs/examples/r.zh-CN.md#run)，使用 Scanpy 请看 [Python 运行步骤](docs/examples/python.zh-CN.md#run)。两份脚本都会保存 `mml-P6.png` 和 `mml-P8.png`，并统计出换了群的 20 个细胞。

## 做单细胞分析时，你也在反复调分辨率吗？

看过几个标志基因的表达情况，你觉得有一小群细胞可能属于同一个亚型，想把它们单独分出来。你在 Seurat 里把分辨率从 0.1 一路试到 1，每次加 0.1，可总是差那么一点。分辨率低了，它们还和别的细胞混在一起。往上调一档，它们自己又分成了好几群。

**“会不会是步长太大，刚好漏掉了我想要的那种分法？”**

于是你把步长减半，按 `0.05、0.10、0.15、…、1` 又试了一轮。这回算了 20 次，还是不满意。再减半就得算 40 次了。可到底试得多细才够？再说，为什么只试到 1 呢？

拿 MML 自带的示例来试试。这批数据来自一项人胚胎干细胞分化研究，共有 **498 个细胞**。我们在同一张共享近邻图（SNN）上用 Simple Louvain 分群，只改变分辨率。

| 分辨率怎么选 | 能找到多少种不同的分群方案 |
| --- | ---: |
| 0.1、0.2、…、1 | 1 种 |
| 0.05、0.10、…、1 | 2 种 |
| 0 到 1 之间的所有取值，包括 0 和 1 | **6 种** |
| 所有非负分辨率，不限群数 | **975 种** |

第一轮试了 10 个分辨率，10 次的结果一模一样。第二轮多算了 10 次，也只多找到一种分法。可在 0 到 1 之间，实际上有 **6 种**分法。比如在 `0.012` 附近，这些细胞会分成 5 群，两轮都没试到。

再把分辨率调到 `2.9`，得到的分群恰好和原研究中的九类细胞最吻合。如果只试到 1，步长再小也找不到它。[看看这两轮漏掉了哪些方案](docs/grid.zh-CN.md)

<a id="先列出所有候选方案再挑选"></a>

## 先用 MML 找出所有分法，再挑合适的那一种

如果你用的是 Seurat，跑完 `FindNeighbors()`，通常就已经有了 MML 需要的 SNN 图，也就是平时 `FindClusters()` 用来分群的那张图。

固定这张图、细胞顺序、算法设置和随机种子，只改变分辨率，MML 就能列出每一种分法，告诉你每个细胞分到了哪一群、在哪些分辨率下能得到这个结果。哪怕某种分法只在一个特定的分辨率下出现，也能找到。

上例用的是近邻数固定的 Jaccard SNN 图。对于这类图，在[下文列出的条件](#数学证明与运行时间)下，**MML 能在多项式时间内穷举 Simple Louvain 在所有非负分辨率下的分群结果。** 用默认的 101 群上限搜索这张图，会保留 303 种分法。主页的内置示例和两份入门教程都取消了这个上限，能找到全部 975 种分法。

**有了 975 种分法，该挑哪一种？** 这得看你关心什么。想知道同一群里的细胞是否比随机情况下联系得更紧密，可以先看 MML 算好的经典模块度。想看看各群在低维空间里分得有多开，可以算轮廓系数或 Dunn 指数。手头有基因表达计数的话，还可以算 CDI。

如果你最在意的还是开头那几个标志基因，也可以根据它们在各群间的表达差异，自己设计一套评分办法。比较分数时，记得看清楚指标是越大越好，还是越小越好。

在这个例子里，经典模块度（Q）最高的是 **P6（8 群）**。把它和原研究的九类标签比较，调整兰德指数（ARI）为 0.93096。按 ARI 排序，最高的是 **P8（9 群）**，得分为 0.97390。多出来的那一群，是从哪儿分出来的？[查看各方案的得分和每个细胞的群号](docs/hesc/methods.zh-CN.md)

| P6 · 8 群 | P8 · 9 群 |
| --- | --- |
| ![P6 的第 7 群有 83 个蓝色细胞](docs/hesc/seurat-p6.png) | ![P8 把其中 20 个细胞分入橙色的第 9 群](docs/hesc/seurat-p8.png) |

看左上角那片蓝色。P6 的第 7 群里有 83 个细胞。到了 P8，其中 63 个还在第 7 群，另外 20 个单独分了出来，就是右图里橙色的第 9 群。其余各群的成员都没变。

两张 UMAP 图里，每个点代表一个细胞。细胞在两张图上的位置完全相同，颜色表示它属于哪一群。

<a id="r"></a>
<a id="python"></a>

<a id="用同一批细胞试一试"></a>

## 想自己试试？

选一种语言，在新文件夹里运行脚本，联网下载示例数据。两份脚本都按 Q 选出 P6，根据[已公布的 ARI 评分](docs/hesc/methods.zh-CN.md)选用 P8，再逐个比较细胞的群号，统计有多少个细胞换了群。

| 使用环境 | 从安装到画图 | 换个指标给方案打分 | 完整代码 |
| --- | --- | --- | --- |
| R · Seurat | [R 入门教程](docs/examples/r.zh-CN.md) | [用 clusterCrit 评分、计算轮廓系数](docs/examples/r.zh-CN.md#geometry) | [R 脚本](docs/examples/first-run.R) |
| Python · Scanpy | [Python 入门教程](docs/examples/python.zh-CN.md) | [用 scikit-learn 评分](docs/examples/python.zh-CN.md#geometry) | [Python 脚本](docs/examples/first-run.py) |

想换成自己的数据、沿用 Seurat 的 Louvain 或 Leiden 算法，或是给分辨率和群数设个上限，都可以直接看教程的后半部分。

[Digits 和 UCI HAR 跨领域实验](docs/cross-domain/README.zh-CN.md)在手写数字图像和手机传感器数据上比较了均匀网格采样、自适应采样与完整枚举的分群结果。

## 数学证明与运行时间

**分辨率有无穷多个，怎么算得完？** 拿一个细胞来说，假设它要在两个群之间选一个。横轴画分辨率，纵轴画它加入各群的得分，就能得到两条直线。只要两条线还没相交，原来得分更高的那个群就一直占优。MML 据此找出选择可能发生变化的交点，分别检查交点本身和两侧的区间。

前面提到的 5 群方案 P3 就只出现在大约 0.01076 到 0.01486 之间。每隔 0.05 试一次，一步就跨过了这整个区间。[查看 P3 的分辨率区间](docs/grid.zh-CN.md)

追踪得分线交点的思路，受 [Gupta 和 Roughgarden 对单参数贪心算法的研究](https://doi.org/10.1137/15M1050276)启发。要把这个思路用在 Louvain 上，得先弄清楚交点最多有多少个，以及在相邻两个交点之间最多要做多少次计算。我们证明了这两个量都能用细胞数的多项式给出上界。[了解相关研究和 MML 的证明](docs/MATHEMATICAL_PROOF.md#related-work)

这个结论适用于近邻数固定、总边权为正的 Jaccard SNN 图。访问细胞的顺序怎么定、细胞什么时候换群、得分相同时选哪一群，这些规则都要固定。用 Seurat Louvain 时，还要固定随机种子、随机启动次数和迭代上限。默认的模块度函数支持 $0 \le r < \infty$，第二种模块度函数只支持 $[0,1]$。

[Simple Louvain 数学证明](docs/MATHEMATICAL_PROOF.md) · [Seurat Louvain 中文证明](docs/seurat/POLYNOMIAL.zh-CN.md) · [Lean 证明与 Leiden 模型](proofs/README.md)

![四种搜索设置下，MML 处理 1,000 到 40,000 个成纤维细胞的用时](docs/benchmarks/runtime.zh-CN.png)

**设了上限，能省多少时间？** 以 40,000 个细胞为例。分辨率和群数都不设上限，平均要算 **5 小时 40 分钟**。如果只关心 101 群以内的方案，平均用时就缩短到 **1 小时 6 分钟**。如果不限群数，但只搜索 0 到 1 这个区间，平均只需 **2 分 31 秒**。不过，像前面 P8 那样只在分辨率大于 1 时才出现的方案，就会被漏掉。

我们从[成纤维细胞图谱](https://doi.org/10.1038/s41586-021-03549-5)中抽取不同数量的细胞，每种样本量各建 5 张 SNN 图。测试均使用 MML 的 Simple Louvain 算法和 8 个工作线程，图载入后开始计时。图中的点表示平均用时，误差线表示上下各一个标准差，横纵轴都用对数刻度。[查看各组用时和参数设置](docs/benchmarks/README.md)

## 参考文献

- 经典模块度 · [Newman & Girvan (2004)](https://doi.org/10.1103/PhysRevE.69.026113)
- 分辨率参数 · [Reichardt & Bornholdt (2006)](https://doi.org/10.1103/PhysRevE.74.016110)
- Louvain 算法 · [Blondel et al. (2008)](https://doi.org/10.1088/1742-5468/2008/10/P10008)
- 单参数贪心算法 · [Gupta & Roughgarden (2017)](https://doi.org/10.1137/15M1050276)
- Leiden 算法 · [Traag et al. (2019)](https://doi.org/10.1038/s41598-019-41695-z)

## 作者

[王俊博（Junbo Wang）](mailto:1124315977@qq.com) · [李国斌（Guobin Li）](mailto:434471183@qq.com) · [Yuepeng Ding](https://github.com/Dofta) · [廖建友（Jianyou Liao）](mailto:liaojy3@mail.sysu.edu.cn)

## 贡献者

- 王俊博、李国斌和廖建友共同开发了 MML，并对文中报告的结果共同负责。
- Yuepeng Ding（[@Dofta](https://github.com/Dofta)）为 [Digits 手写数字识别和 UCI HAR 人体活动识别实验](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/tree/experiments/cross-domain-digits-har)编写了实验方案、分析代码和[结果报告（英文）](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/blob/2be95096b9f7df3f5ee70e468c0753d0891918b0/experiments/cross_domain/v2/README.md)。

## 如何引用

可使用以下 BibTeX 条目引用 [MML 预印本](https://doi.org/10.64898/2026.12.13.773765)。

```bibtex
@article{wang2026mml,
  author  = {Junbo Wang and Guobin Li and Yuepeng Ding and Junrong Chen and
             Gen Li and Suijun Chen and Junbo Zeng and Jianyou Liao and
             Yiqing Zheng and Maojin Liang},
  title   = {Polynomial-time enumeration of {Louvain} clusterings across all
             resolution values in single-cell {RNA} sequencing},
  journal = {bioRxiv},
  year    = {2026},
  month   = dec,
  note    = {Preprint},
  doi     = {10.64898/2026.12.13.773765},
  url     = {https://doi.org/10.64898/2026.12.13.773765}
}
```

[bioRxiv v1](https://www.biorxiv.org/content/10.64898/2026.12.13.773765v1) 于 2026 年 12 月 15 日上线。该版本所用代码：[R 包与 Lean 证明（v0.3.1.9080）](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/tree/v0.3.1.9080) · [补充图 7 的代码](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/tree/fd5785f388fa3a618cfd72321fe0d2d4fdeb34e2/experiments/cross_domain/v2)。

v0.3.1.9080 发布后，仓库补上了 Seurat Louvain 的 Lean 证明。[这份证明目录](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/blob/14a8d0323450c7f4f1d94d7f861148467f0e3a9f/proofs/README.md)收录了 Simple Louvain、Seurat Louvain 和 Leiden 三种模型的证明。

[提问与反馈](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/issues) · [仓库许可证](LICENSE) · [R 包许可证](MML/inst/COPYING) · [Python 包许可证](python/COPYING)

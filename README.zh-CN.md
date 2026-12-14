# MML — Maximum Modularity in Louvain

**[English](README.md)** · **简体中文**

## 最新 Beta · MML 0.3.1.9077.1（R 包）

[Windows 安装包，适用 R 4.6（.zip）](https://raw.githubusercontent.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/c6306e2e252646c1c84a06c15699351dbc1cf444/pending/9077.1/downloads/MML_0.3.1.9077.1.zip) · [R 源码包（.tar.gz）](https://raw.githubusercontent.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/c6306e2e252646c1c84a06c15699351dbc1cf444/pending/9077.1/downloads/MML_0.3.1.9077.1.tar.gz) · [断点续跑说明](pending/9077.1/README.zh-CN.md) · [Linux 线程设置](pending/9077.1-glibc/README.zh-CN.md)

使用 Simple Louvain 时，可以保存已完成的分辨率区间，中断后继续运行，也可以在恢复时更改线程数。 可用以下命令从 `beta` 分支安装源码。

```r
remotes::install_github("BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain",
                        ref = "beta", subdir = "pending/9077.1/MML")
```

安装后，运行 `MML::VerifyLouvainExample("hesc")` 可核对内置的 498 细胞示例。该示例覆盖全部非负分辨率，得到 975 种分群和 992 段区间。

### 历史版本与项目资料

**[工程候选版 MML 0.3.1.9074](pending/9074/README.zh-CN.md)**

**[工程候选版 MML 0.3.1.9072](pending/9072/README.zh-CN.md)**

**[工程候选版 MML 0.3.1.9070](pending/9070/README.zh-CN.md)**

**[工程候选版 MML 0.3.1.9068](pending/9068/README.zh-CN.md)**

**[工程候选版 MML 0.3.1.9066](pending/9066/README.zh-CN.md)**

**[工程候选版 MML 0.3.1.9064](pending/9064/README.zh-CN.md)**

**[工程候选版 MML 0.3.1.9062](pending/9062/README.zh-CN.md)**

**[工程候选版 MML 0.3.1.9060](pending/9060/README.zh-CN.md)**

**[MML 0.3.1.9058 工程版更新](pending/9058/README.zh-CN.md)** · 源码、安装方法及 Özel 上与 9052 的耗时对照。

**[最新工程候选版 MML 0.3.1.9052](pending/9052/README.zh-CN.md)** · 源码、安装方法及 Özel 验证结果。

**[MML 待更新源码与使用说明](pending/README.zh-CN.md)** · 本分支在 `pending/` 下新增 R 常规版（9047）、R 工程版（9048）和两套 Python 实现。

**MML 穷举分群方案，研究者选择评价指标。** 给定近邻数 $k$ 固定的 Jaccard 共享近邻图（SNN），固定 Louvain 的细胞访问顺序、移动规则、收缩规则和平局规则，只改变分辨率 $r$。MML 能在多项式时间内列出所有非负实数分辨率下可得到的不同最终划分，包括只在单个临界点出现的划分。

研究者可以根据自己的问题定义评分函数，对每个满足该指标适用条件的划分计算得分。使用同一批候选，就能比较不同指标给出的结果，或找出某个指标下得分最优的划分。经典 Newman–Girvan 模块度 $Q$ 是可选指标之一，R 包已提供它的得分。

## 新分析推荐使用 MML Beta 13

MML 的 Simple Louvain 引擎根据输入图选择初始分辨率区间。搜索中出现分叉时，空闲线程可以接手其中一条分支，沿用分叉处保存的分群状态继续计算。初始切点由图中至多 4,096 条边估计。MML 仍遍历指定范围内的所有分辨率，包括精确端点。

在两张健康成纤维细胞 SNN 图上，四线程完整枚举 **5,000 个细胞用时 123.66 秒**，得到 18,147 种划分；**10,000 个细胞用时 585.11 秒**，得到 38,805 种划分。两次计时都覆盖在已建图上运行的整次 R 函数调用，保留所有群数。[基准数据与参数](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/blob/v0.3.1.9013-beta.13-mml/validation/BETA13_BENCHMARK.md)

在 1,000 至 20,000 个健康成纤维细胞构成的图上，Simple Louvain 引擎在 Intel Core i7-13700K 上用四线程枚举，实测耗时的经验拟合为 $T(n) \approx 575(n/10{,}000)^{2.29}$ 秒。对于 20,000 个细胞，引擎在 **2,750.26 秒（45 分 50 秒）内枚举出 84,509 种划分**。本次测试用本地 R 代码逐列整理输出，完整调用共用时 2,759.29 秒。

![1,000 至 20,000 个健康成纤维细胞的四线程枚举实测耗时与拟合曲线](docs/benchmarks/beta13-runtime-fit.svg)

散点表示枚举引擎在四张预先构建的 SNN 图（$k=20$）上的实际用时，覆盖全部非负分辨率和全部群数。5,000 细胞的点取两次运行的平均值。[实测耗时与拟合值](docs/benchmarks/beta13-runtime-fit.tsv)

**MML 的 R 包。** 包名为 `MML`，版本为 0.3.1.9013。[Windows x64 安装包，适用 R 4.6.x](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/download/v0.3.1.9013-beta.13-mml/MML_0.3.1.9013.zip) · [R 源码包](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/download/v0.3.1.9013-beta.13-mml/MML_0.3.1.9013.tar.gz)

**MML 的 Python 包。** Python 3.10 及以上用户可安装 `mml-clustering` 0.3.1b13，用 `import mml_clustering` 在 SciPy 稀疏矩阵和 AnnData 的 SNN 图上运行 MML。[Windows x64 wheel](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/download/v0.3.1.9013-beta.13-mml/mml_clustering-0.3.1b13-py3-none-win_amd64.whl) · [Linux x86-64 wheel](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/download/v0.3.1.9013-beta.13-mml/mml_clustering-0.3.1b13-py3-none-manylinux_2_28_x86_64.whl) · [Python 源码包](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/download/v0.3.1.9013-beta.13-mml/mml_clustering-0.3.1b13.tar.gz) · [中文安装说明与示例](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/blob/v0.3.1.9013-beta.13-mml/python/README.zh-CN.md)

[Beta 13 发布说明](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/tag/v0.3.1.9013-beta.13-mml) · [SHA-256 校验值](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/download/v0.3.1.9013-beta.13-mml/SHA256SUMS) · [下载 Lean 证明包](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/download/v0.3.1.9013-beta.13-mml/MML_Beta13_Lean.zip) · [Beta 版本归档](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/blob/v0.3.1.9013-beta.13-mml/archive/beta-releases/README.md) · [稳定版 v0.3.0](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/tag/v0.3.0) · [数学推导](docs/MATHEMATICAL_PROOF.md) · [Lean 源码](lean/)

## MML 覆盖全部可达划分

在 Louvain 的每一步，候选移动的增益都是 $r$ 的一次函数。MML 从 $r=0$ 出发，追踪到下一个可能改变选择的交点，分别检查交点本身与紧邻它右侧的选择，并在群收缩后继续追踪。最后一条轨迹覆盖从最后一个临界点右侧直至正无穷的整个区间。追踪评分交点的思路来自对单参数贪心算法的研究。[Gupta 与 Roughgarden，2017，§§3.3.3–3.3.4](https://doi.org/10.1137/15M1050276)

### Lean 证明了穷举完整性和多项式运算上界

设 $S$ 为由 $n$ 个细胞构成的 Jaccard SNN 图，每个细胞有 $k>0$ 个近邻，剪枝规则对称。记 $E(S)$ 为 MML 枚举得到的有限划分集合。给定分辨率 $r$，从每个细胞各自成群开始，指定的确定性 Louvain 最终返回的规范划分记作 $L_S(r)$。

1. **穷举无遗漏，且每次运行结果唯一。** 对任意划分 $P$，都有

   $$P\in E(S) \quad\Longleftrightarrow\quad \exists\,r\in[0,\infty)\; L_S(r)=P.$$

   对每个实数 $r$，算法都会终止并返回唯一的规范划分。双向等价保证了在某段区间出现的划分和只在单个临界点出现的划分都会被列入，且列出的每项都能实际取得。[`louvain_enumeration_exact`](lean/RawJaccard.lean#L153) · [`raw_total_unique`](lean/RawJaccard.lean#L159)

2. **运算次数具有多项式上界。** 对每个固定的正整数 $k$，存在只依赖于 $k$ 的常数 $C(k)$，使得对任意 $n>0$ 和任意这样的图 $S$，稠密参考算法的运算次数均不超过 $C(k)n^{14}$。该模型对精确算术和随机访问按单位成本计数，包括建图、枚举、去重、计算内置经典模块度和收集全部最高分划分。ROGUE、SCCAF 和 Silhouette 在获得划分后另行计算，各自的评分耗时应另外计入。[`arithmetic_n14`](lean/ArithmeticBound.lean#L99) · [成本模型与构建说明](lean/README.md)

3. **经典模块度评分准确，且包含全部并列最高分方案。** 对总边权为正的图，设 $Q_S(P)$ 为划分 $P$ 在原图上的经典模块度。评分表为每个 $P\in E(S)$ 恰好保留一行，分数为 $Q_S(P)$。若研究者选择此指标，最高分划分的集合恰好是

   $$\{P\in E(S)\mid \forall P'\in E(S),\;Q_S(P')\le Q_S(P)\}.$$

   因此即使多个可达方案并列最高，也能将它们全部列出。[`scores_raw_exact`](lean/ScoredPath.lean#L37) · [`distinct_scores`](lean/ScoredPath.lean#L42) · [`best_exact`](lean/JaccardProgram.lean#L102)

## SNN 平均度有界时，稀疏扫描的运算上界为 $O_k(n^7)$

在单细胞分析中，剪枝后的 SNN 可以按稀疏图存储，逐条扫描非零边。记不同细胞间的无向边数为 $m$。当 $m\le c n$，且 $c$ 与细胞数无关时，SNN 的平均度有界。固定近邻数 $k$、常数 $c$ 和初始分割区间数后，稀疏算法穷举全部可达划分的算术运算上界为 $O(n^7)$。HESC 图有 498 个细胞、14,224 条边，平均每个细胞连接 57.1 个细胞。

<details>
<summary>稀疏上界的推导</summary>

1. **临界点数。** 固定 $k$ 后，清除 Jaccard 分母可将每条边的权重转成有界整数，上界只依赖 $k$。各细胞整数化加权度之和因此满足 $T=O_k(m)$。若 $T>0$，缩放后的划分得分可写为 $Ta-rb$，其中 $a,b$ 为整数，$0\le a\le T$，$0\le b\le T^2$。孤立交点的形式是 $T\Delta a/\Delta b$，所以候选临界点有 $O(T^3)$ 个。每个临界点及其右极限各运行一条轨迹，轨迹总数仍为 $O(T^3)$。[临界点计数](lean/BreakpointCount.lean)
2. **每条轨迹的扫描成本。** 每次接受移动都在 $O(T^3)$ 种目标系数对中严格前进，右极限运行在同分时按斜率比较。群收缩保留得分，至多 $n$ 个层级每层最多另加一轮无移动扫描，因此每条轨迹至多需要 $O(T^3+n)$ 轮。每轮只遍历各细胞、已存的非零边和相邻候选群，成本为 $O(n+m)$。代入 $m=O(n)$，全部扫描的成本为 $O_k(n^3)\times O_k(n^3)\times O(n)=O_k(n^7)$。[移动循环](MML/src/path.cpp#L135)
3. **计入收缩和输出。** 设去重前有 $B=O(T^3)$ 个输出，即便将长度为 $n$ 的分群标签向量两两比较，去重也至多需要 $O(nB^2)=O_k(n^7)$ 次操作。为不同输出计算经典模块度另外需要 $O(B(n+m))$ 次操作。当前 C++ 实现在扫描时顺序遍历邻接表，使用按群编号索引的数组累加权重。收缩时要向有序映射插入边，每层至多需要 $O(m\log n+n)$ 次操作，每条轨迹至多 $n$ 层，因此所有轨迹的这部分成本在稀疏条件下至多为 $O_k(n^5\log n)$。用有序映射索引输出划分至多比较 $O(nB\log(B+1))$ 个细胞标签。这两项都在上面的运算次数界内。[群收缩](MML/src/path.cpp#L178) · [划分索引](MML/src/shared_scan.h#L36)

</details>

## 评价指标决定了 HESC 中得分最高的划分

在人胚胎干细胞分化数据中，MML 为 498 个细胞（$k=20$）找到了 **975 种不同划分**，覆盖 992 个分辨率段。下表分别列出每个指标在其适用范围内得分最高的划分。[HESC 数据，GEO GSE85066](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE85066)

| 评价指标 | 最高分划分 | 群数 | 得分 | 可评分方案数（共 975 种） | 可取得该划分的 $r$ 示例 |
| --- | --- | ---: | ---: | ---: | ---: |
| ROGUE | P12 | 9 | 0.999789 | 60 | 4 |
| SCCAF 自投影准确率 | P1 | 3 | 1.000000 | 73 | 0 |
| 平均 Silhouette 轮廓宽度 | P6 | 8 | 0.521489 | 974 | 1 |
| 调整兰德指数（ARI） | P8 | 9 | 0.973899 | 975 | 2.9 |
| 经典模块度 | P6 | 8 | 0.863349 | 975 | 1 |

ROGUE 用 recount3 的基因读数估计衡量群内表达的均一性。SCCAF 衡量基因表达预测留出细胞群标签的准确率。Silhouette 在建图使用的前 10 个主成分上衡量群间分离程度。ARI 衡量划分与已有 9 类注释的吻合度。[评分规则与复现代码](docs/hesc/methods.zh-CN.md)

[全部 975 种划分的评分表](docs/hesc/partition-scores.csv) · [最高分方案的逐细胞群标签](docs/hesc/winning-memberships.csv)

## 安装 MML 的 R 包

请在 R 中运行适用于本机平台的命令，安装 MML Beta 13（版本 0.3.1.9013）。本版在 Windows 上通过了 `R CMD check`，其中包括八套回归测试。[R 包测试](MML/tests/)

**64 位 x86 Windows，R 4.6.x。** 可以直接安装预编译的二进制包。

```r
install.packages(c("Matrix", "parallelly", "Rcpp", "SeuratObject", "withr"))
release_url <- "https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/download/v0.3.1.9013-beta.13-mml"
install.packages(paste0(release_url, "/MML_0.3.1.9013.zip"),
                 repos = NULL, type = "win.binary")
```

**Linux、macOS 或从源码安装的 Windows。** 源码安装需要 R ≥ 4.2 和支持 C++17 的编译工具。

```r
install.packages(c("Matrix", "parallelly", "Rcpp", "SeuratObject", "withr", "BH"))
release_url <- "https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/download/v0.3.1.9013-beta.13-mml"
install.packages(paste0(release_url, "/MML_0.3.1.9013.tar.gz"),
                 repos = NULL, type = "source")
```

## HESC 示例可复现分群并按自定义指标评分

包内示例会重新穷举分群，逐项核对每个细胞的分群标签、精确区间端点、模块度得分和推荐结果。`mml$partitions` 的每一行是一个细胞，每个以 `P` 开头的列是一种划分下所有细胞的分群标签。

```r
library(MML)
hesc <- VerifyLouvainExample("hesc")
mml <- MMLResults(hesc)
mml$partitions[1:5, c("cell", "P6", "P8")]
```

运行 ARI 示例前，请执行一次 `install.packages("mclust")`。下方的评分函数会将每种候选划分与 HESC 已有注释进行比较。换用其他指标时，替换 `score_partition()` 即可。最后一行可直接查看包内的经典模块度结果，供对照。

```r
partitions <- mml$partitions
reference <- hesc$reference_annotation[match(partitions$cell, colnames(hesc))]
score_partition <- function(groups) mclust::adjustedRandIndex(groups, reference)

candidates <- partitions[setdiff(names(partitions), "cell")]
scores <- vapply(candidates, score_partition, numeric(1))
scores[scores == max(scores)]
#        P8
# 0.9738988

mml$scores[mml$scores$is_max, c("partition", "n_clusters", "modularity")]
# P6    8    0.8633487
```

对自己的 SNN 图可使用 `EnumerateLouvain()`。Beta 13 默认保留群数不超过 101 的划分，设置 `max_clusters = Inf` 可保留所有群数。默认搜索范围为 $[0,\infty)$。设置 `workers = 1L` 可用单线程运行，也可用 `workers` 指定线程数。Simple 默认采用 `split_points = "auto"`，根据图选择切点。传入切点向量即可指定初始区间。设置有限的 `r_max` 后，候选划分覆盖所选范围。[R 包与并行参数](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/blob/v0.3.1.9013-beta.13-mml/MML/README.md)

## 作者

- **王俊博（Junbo Wang）** · [1124315977@qq.com](mailto:1124315977@qq.com)
- **李国斌（Guobin Li）** · [434471183@qq.com](mailto:434471183@qq.com)
- **Ding Yuepeng** · [@Dofta](https://github.com/Dofta)
- **廖建友（Jianyou Liao）** · [liaojy3@mail.sysu.edu.cn](mailto:liaojy3@mail.sysu.edu.cn)

## 贡献者

王俊博、李国斌、廖建友共同开发 MML。三位开发者对本项目报告的结果共同负责。**论文正在写作中，引用前请联系作者。**

Ding Yuepeng（[@Dofta](https://github.com/Dofta)）为 [Digits 手写数字识别和 UCI HAR 人体活动识别实验](experiments/cross_domain/)编写了实验方案、分析代码和[结果报告（英文）](experiments/cross_domain/v2/README.md)。

[Louvain 算法 · Blondel 等，2008](https://doi.org/10.1088/1742-5468/2008/10/P10008) · [经典模块度 · Newman 与 Girvan，2004](https://doi.org/10.1103/PhysRevE.69.026113) · [分辨率参数 · Reichardt 与 Bornholdt，2006](https://doi.org/10.1103/PhysRevE.74.016110)

[更名前的 R 包（old 分支）](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/tree/old) · [原项目首页归档](docs/archive/README-before-MML.md) · [按原版本浏览归档首页及其链接](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/blob/168f96cf690151580b91c99a59655e68d2cabcf1/README.md) · [仓库许可证](LICENSE) · [R 包许可证](MML/DESCRIPTION)

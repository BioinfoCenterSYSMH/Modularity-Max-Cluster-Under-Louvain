# MML 0.3.1.9079 按单例处理后的群数筛选 Seurat Louvain 分群

[English](README.md) · [Windows 安装包，适用于 R 4.6 x64](downloads/MML_0.3.1.9079.zip) · [R 源码包](downloads/MML_0.3.1.9079.tar.gz) · [数学证明](PROOF.zh-CN.md) · [文件校验值](SHA256.json)

要找出最多 101 群的所有分群方案，可以直接搜索全部非负分辨率。Seurat Louvain 引擎先考虑只有一个细胞的群会怎样处理，再判断群数是否超限。在一张含 406 个细胞的 PBMC3k 图上，分辨率为 8 时，原始结果有 162 群，其中 106 群各含一个细胞。把这些细胞归入其余群后，最终只有 56 群，符合要求。

## 搜索全部非负分辨率

下面假设 Seurat 对象 `obj` 中已有一张用 20 个近邻构建的 Jaccard SNN 图。安装好依赖包，将下载的 ZIP 文件放在工作目录中，在新的 R 会话中运行以下代码。

```r
install.packages("MML_0.3.1.9079.zip", repos = NULL, type = "win.binary")
library(MML)
out <- EnumerateLouvain(
  obj, graph = "RNA_snn", k = 20L, weights = "jaccard",
  workers = 1L, split_points = numeric(), r_max = Inf, max_clusters = 101L,
  louvain_engine = "seurat",
  seurat.control = list(algorithm = 1L, keep.raw = FALSE,
                        modularity.fxn = 1L, group.singletons = TRUE,
                        n.start = 10L, n.iter = 10L, random.seed = 0L,
                        resolution = 0.8)
)
fit <- MMLResults(out)
fit$intervals
fit$queries
fit$settings$search_plan$certified_exclusions
```

当 `modularity.fxn = 1L` 时，`r_max = Inf` 覆盖全部非负分辨率，`resolution = 0.8` 额外查询 0.8 处的分群。模块度设置 2 沿用 Seurat 的上限 1。选择 `algorithm = 2L` 可启用多层细化。两种 Louvain 算法都支持以下输出方式。

| 选项 | 返回内容 | 可以省去的工作 |
|---|---|---|
| `keep.raw = TRUE`（默认） | 全部七项结果，含原始分群、原始区间及查询对应的原始编号 | 提前算出最终群数，超限时省去逐个为单例选择接收群的计算 |
| `keep.raw = FALSE` | 最终分群、精确区间、评分、推荐结果、查询和查询对应的细胞归属。省略原始表，`queries$raw_partition` 置为 `NA` | 还可跳过已经证明所有启动都超限的区间。当各次启动都超限时，省去追踪启动之间评分交点的计算 |

一次随机启动即使超限，也可能比其他符合上限的启动得分更高。MML 先按原有评分和平局规则选出赢家，再按赢家的最终群数筛选。[数学证明](PROOF.zh-CN.md)给出了群数下界、临界点归属和整数比较的依据。Simple 和 Leiden 沿用原路径，新增的精简输出选项仅适用于 Seurat Louvain。

## 406 个细胞的实测结果

测试使用 Windows x64、R 4.6.0、Seurat 5.5.0 和一个计算线程。下表每项设置各运行一次，均采用 10 次随机启动、每次最多 10 轮迭代、随机种子 0。耗时包含公开枚举调用和生成用于比对的分群标识。进程峰值提交内存包含 R 及其依赖。

| 分辨率范围和群数上限 | 输出 | 9078 耗时 | 9079 耗时 | 分群种数 / 区间数 | 峰值提交内存 MiB，9078 → 9079 |
|---|---|---:|---:|---:|---:|
| [0, 1]，不限群数 | 完整 | 36.95 秒 | 7.20 秒 | 11 / 12 | 472.82 → 472.37 |
| [0, 5]，不限群数 | 完整 | 611.03 秒 | 97.95 秒 | 1,023 / 1,263 | 492.16 → 491.59 |
| [0, ∞)，最多 101 群 | 完整 | 30 分钟超时 | 219.14 秒 | 2,360 / 2,714 | — → 513.49 |
| [0, ∞)，最多 101 群 | 精简 | — | 216.55 秒 | 2,360 / 2,714 | — → 508.67 |

两个有限范围内，新旧版本的七项结果逐项完全一致。在不限群数时，旧版耗时分别为新版的 5.13 倍和 6.24 倍。对于整数化后总加权度能用 63 位表示的图，9079 用 64 位整数存储权重。在支持 128 位整数的环境中，程序先用整数估算出得分的上下界。两个群的得分范围有重叠时，再用任意精度整数精确判断。两个版本在上述范围内计算的临界点及右极限次数相同。

采用 10 次启动搜索全域时，[9078 达到时限](validation/timeout.json)。另用 9078 在[33 个固定分辨率](validation/fixed-comparison.json)处独立核对，每个点的 406 个原始细胞标签都与新版一致。10 次启动下的全域逐项对照尚未完成。

9079 两种模式共有的最终结果完全一致。3,060 种带编号的原始分群中，有 1,433 种超过 101 群，其中 1,432 种在归并单例后符合要求。最终只排除了所有细胞各自成群的一种情况。根据图结构能提前排除的区间从约 531.54 开始。精简模式使返回的 R 结果对象从 11.61 MiB 缩小到 5.49 MiB。两种模式各测一次，约 1% 的耗时差仍需重复测试。[10 次启动的记录](validation/ten-starts.json) · [各查询点的群数](validation/probe.tsv)

另做了[一次随机启动的全域对照](validation/one-start.json)，群数上限同为 101。新旧版本的七项结果逐项一致，共有 906 种分群、961 段区间。9078 的公开调用耗时 149.08 秒，9079 两次耗时 16.80 秒和 16.28 秒，平均 16.54 秒。旧版耗时为新版均值的 9.01 倍。这组实验采用一次启动，单独记录进程峰值工作集，计时和内存口径与上表不同。

## 群数上限在什么情况下能省去搜索

在一张由 203 对互不相连的节点组成的[构造图](validation/matching.R)上，只有分辨率落在 `[406, 41412)` 时才符合群数上限。如果一超限就停，会漏掉全部 101 个合格区间。精简模式根据群数下界跳过两侧的超限区间，把右极限计算从 204 次减到 101 次，保留了相同的最终结果。[计算次数](validation/matching.json)

软件包的 12 个测试脚本[全部通过](validation/00check.log)。[128 组小图测试](validation/edge-comparison.json)覆盖两种 Louvain 算法、两种模块度设置、单例处理开关、单线程与双线程，以及需要大整数的输入。[独立程序](validation/audit.py)在两种目标下核查了边权取 0、1、2 的全部 729 张四节点图，并验证了 60,000 次整数比较。[核查结果](validation/independent.json)

[验证目录](validation/)提供汇总结果和脚本。PBMC3k 对照脚本所需的冻结图和原始运行结果另存。本版沿用 MML 对 Seurat 的精确算术定义。原生 Seurat 使用双精度，在得分极接近时可能产生差异。[9078 的实例](../9078/README.zh-CN.md)

### 重复验证

脚本会写入新的结果文件，请在本目录的副本中运行。把 9078 和 9079 分别装到两个 R 库，用 `MML9078_LIB` 和 `MML9079_LIB` 指定各自的库目录。安装软件包依赖、jsonlite 和 Python 3 后，以下核查可以直接运行，无需细胞数据。

```sh
python validation/audit.py
Rscript --vanilla validation/matching.R
Rscript --vanilla validation/edge_cases.R old
Rscript --vanilla validation/edge_cases.R new
```

复核存档的实测结果时，`MML_FROZEN_GRAPH` 指向以 `$g` 保存图的 RDS 文件，`MML_TRIALS` 指向存档结果目录，`MML9078_SRC` 指向 9078 的 C++ 源码目录。脚本从这些变量读取 Windows 路径。[构建记录](validation/build-verification.json)包含源码和安装包核验结果，以及原有并行回归测试要求的两个核设置。

<a id="五种评价指标给出了各自的-hesc-分群结果"></a>

# 用五种指标给 HESC 的分群方案打分

[English](methods.md) · **简体中文**

换个指标，选出的分群会一样吗？以人胚胎干细胞分化研究中的 498 个细胞为例，MML 一共找到了 975 种分群方案。按平均轮廓系数或经典模块度来选，排在首位的都是 **P6（8 群）**。与原研究的 9 类细胞注释最吻合的却是 **P8（9 群）**。这两种方案到底差在哪儿？打开[细胞分群表](winning-memberships.csv)，对照两列群号，就能看到哪些细胞分到了一起。

## 给 975 种分群排序

先下载[评分表](partition-scores.csv)。在保存这张表的文件夹里，选用下面的 R 或 Python 代码，就能看到平均轮廓系数最高的三种方案，不用另装软件包。这里的五项指标都是分数越高越好。遇到空白也不用删掉整行。只有当你选的那一项没有得分时，代码才会跳过这个方案。

### R

```r
scores <- read.csv("partition-scores.csv")
metric <- "silhouette_mean"
ranked <- order(scores[[metric]], decreasing = TRUE, na.last = NA)
scores[head(ranked, 3), c("partition", "n_clusters", metric)]
```

### Python

```python
import csv

metric = "silhouette_mean"
with open("partition-scores.csv", encoding="utf-8", newline="") as f:
    rows = [row for row in csv.DictReader(f) if row[metric]]
rows.sort(key=lambda row: float(row[metric]), reverse=True)
for row in rows[:3]:
    print(row["partition"], row["n_clusters"], row[metric])
```

排在前三位的依次是 **P6、P5、P11**。其中 P6 的平均轮廓系数为 0.521489。想看看换个指标后排名会怎么变，把 `metric` 改成 `"ARI_reference"`、`"classical_Q"`、`"rogue_weighted_mean"` 或 `"sccaf_accuracy"` 即可。只有 ARI 需要用到参考注释。排序用的是四舍五入前的分数。遇到并列第一的情况，记得把并列的方案都保留下来。

<a id="各个指标衡量不同的分群特征"></a>

## 这五个指标各自看什么？

- **ROGUE 看同一群细胞的基因表达有多相似。** 我们把这 498 个细胞与 SRP073808 中的测序记录一一对应，按 recount3 的默认方法估算读数。对每个细胞，我们将各基因的碱基覆盖总量分别除以该文库的平均比对长度，再四舍五入到整数。得到的矩阵有 63,856 行，每行对应一个 GENCODE v26 基因。

  计算 ROGUE 时，我们把所有细胞当作一个样本，在原作者的程序里选择全长测序模式（$K=500$）。每群至少要有 10 个细胞，且各群的纯度得分都必须是有限值。我们按各群的细胞数加权，算出平均纯度，作为整套方案的得分。共有 60 种方案满足条件。

  如果改用原研究公开的 TPM 表达量，按同样的方法汇总，得分最高的是 P60（20 群，0.991770）。这组对照结果单独列在 CSV 的 `rogue_TPM_sensitivity` 一栏。[细胞与测序记录的对应表](cell-runs.tsv) · [recount3 读数换算](https://research.libd.org/recount3/reference/compute_read_counts.html) · [ROGUE 原文](https://doi.org/10.1038/s41467-020-16904-3)
- **SCCAF 看模型能不能根据基因表达，预测没参与训练的细胞属于哪一群。** 我们用的是 SCCAF 0.0.10 的 `self_projection` 函数。输入数据来自 Seurat 的 RNA 数据层，共 24,789 个基因。原研究公开的表达量经归一化后取对数，归一化时的缩放因子为 10,000。分类器沿用默认设置，采用带 L1 正则化的逻辑回归。我们依次把随机种子设为 1、2、3，每次都按群分层抽样，一半细胞用于训练，另一半用于测试。每次抽样后，训练集和测试集里都要有来自各群的细胞。共有 73 种方案符合条件。我们把三次测试的准确率取平均，作为最终得分。

  以 P1 为例，三次测试中，模型每次都准确预测了全部 249 个测试细胞的群号。这套方案把 51 个 H7hESC 细胞分为一群，55 个 LatM（侧中胚层）细胞分为一群，其余 7 类的 392 个细胞合在一群。这里的“预测正确”，指的是模型给出的群号和这套分群方案中的群号一致。[SCCAF 原文](https://doi.org/10.1038/s41592-020-0825-9) · [软件版本](https://pypi.org/project/SCCAF/0.0.10/)
- **轮廓系数（Silhouette）看各群分得有多开。** 我们用建 SNN 图时的前 10 个主成分计算细胞间的欧氏距离，再算出每个细胞的轮廓系数，最后对所有细胞取平均。如果某个细胞单独成群，它的轮廓系数按零计算。群数在 2 到 497 之间的方案都能打分，共 974 种。[原始主成分坐标](hesc-pca.csv) · [R 实现](https://stat.ethz.ch/R-manual/R-devel/library/cluster/html/silhouette.html) · [Rousseeuw，1987](https://doi.org/10.1016/0377-0427%2887%2990125-7)
- **调整兰德指数（ARI）看分群结果与原研究的 9 类注释有多吻合。** 计算 **经典模块度** 时，我们用同一张 SNN 图给所有方案打分，并把评分时的分辨率统一设为 1。全部 975 种方案都有这两项得分。R 包还把经典模块度的精确值保存为分数。[数据来源](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE85066)

## 复现评分的步骤

先[安装 R 版 MML](../../README.zh-CN.md)，再把这个仓库下载到本地。下面的命令都在 `docs/hesc` 文件夹里运行。MML 0.3.1.9080 自带的 HESC 图和分群标签与原分析所用的文件完全一致。标签矩阵每列对应一种方案，顺着这一列往下看，就能查到每个细胞的群号。[读取数据的脚本](hesc_data.R)会逐个核对文件的 SHA-256 校验值。

### 在本机重算平均轮廓系数

安装 R 包 `cluster` 后，运行以下命令。

```sh
Rscript score_silhouette.R hesc-pca.csv silhouette_scores.csv
```

用 `partition` 这一列把两张表里的方案一一对应起来，再对照新表的 `mean_silhouette_width` 和原表的 `silhouette_mean`。我们用 MML 0.3.1.9080 重新算了一遍，974 种方案的得分与原表相比，绝对差都小于 10⁻¹²。还有一种方案 P975，每个细胞都单独成群，算不出平均轮廓系数，所以两张表都把这一格留空了。

### 用表达数据重算 ROGUE 和 SCCAF

下面的脚本会自动下载并核对计算这两项指标所需的原始表达数据。[HESC 表达对象](https://github.com/BioinfoCenterSYSMH/SUN-Project/blob/fce0623bb02f3e6292a9421c0af23acfc6a0abc7/data/hesc_demo.rda)

```r
install.packages(c("data.table", "digest", "dplyr", "R.utils", "remotes", "tibble"))
remotes::install_github("PaulingLiu/ROGUE@6e1c8f9ee419c8c323ce9816841f78545dc17bf9")
```

```sh
Rscript prepare_rogue.R rogue_input cell-runs.tsv
Rscript score_rogue.R rogue_input/hesc_recount3_read_estimates.rds rogue_scores.csv

Rscript prepare_sccaf.R sccaf_input
python -m pip install numpy==1.26.4 scipy==1.14.0 scikit-learn==1.4.2
python -m pip download --no-deps --dest deps SCCAF==0.0.10
python score_sccaf.py --data sccaf_input --deps deps --workers 2
```

评分表（CSV）里每行是一种分群方案。如果某一项得分空着，可以看对应的状态列，了解原因。`sccaf_correct_seed*` 这三列分别告诉你，每次测试的 249 个细胞中，模型预测对了多少个。

如果从低到高调分辨率，某种分群方案从哪里开始出现？先看 `first_r_lower`，它给出该方案第一个区间左端点的精确值。再看 `first_r_included`，就知道分辨率恰好等于这个值时，能不能得到这套方案。

[原分析所用的 R 包（v0.3.0）](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/tag/v0.3.0)

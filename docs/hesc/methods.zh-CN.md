# 五种评价指标给出了各自的 HESC 分群结果

[English](methods.md) · **简体中文**

换一种评分方法，选出的分群会变吗？对于人胚胎干细胞分化研究中的 498 个细胞，MML 找到了 975 种分群。平均轮廓系数和经典模块度都选出 **P6（8 群）**，与已有 9 类注释最吻合的是 **P8（9 群）**。打开[各项最高分方案的逐细胞标签](winning-memberships.csv)，即可比较这两种划分把哪些细胞分到了一起。

## 给 975 种分群排序

下载[评分表](partition-scores.csv)，在文件所在目录任选下面一段代码运行。无需安装额外的软件包，就能列出平均轮廓系数最高的三种划分。这里的五项指标都是得分越高越好。空白表示该项没有可用得分，排序时只跳过当前指标为空的行。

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

结果依次为 **P6、P5、P11**。P6 的平均轮廓系数为 0.521489。把 `metric` 改成 `"ARI_reference"`、`"classical_Q"`、`"rogue_weighted_mean"` 或 `"sccaf_accuracy"`，即可比较其他指标的排名。只有 ARI 需要参考注释。示例按舍入前的分数排序，若最高分并列，所有同分方案都应保留。

## 各个指标衡量不同的分群特征

- **ROGUE 衡量群内表达的均一性。** 我们将 498 个细胞逐一对应到 SRP073808 的测序记录，采用 recount3 默认的基因读数估计方法，将每个基因的碱基覆盖总量除以该文库的平均比对长度，再取整，得到含 63,856 个 GENCODE v26 基因行的矩阵。将全部细胞合为一个样本，使用原作者 ROGUE 实现的全长测序设置（$K=500$），每个群至少 10 个细胞。整套划分取各群纯度按细胞数加权的平均值，并要求每个群的得分均为有限值。共有 60 种划分获得评分。另以该研究公开的 TPM 表达量检验输入尺度的影响，同一汇总规则选出 P60（20 群，0.991770）。CSV 中的 `rogue_TPM_sensitivity` 单列这项对照。[细胞与测序记录的对应表](cell-runs.tsv) · [recount3 读数换算](https://research.libd.org/recount3/reference/compute_read_counts.html) · [ROGUE 原文](https://doi.org/10.1038/s41467-020-16904-3)
- **SCCAF 衡量留出细胞群标签的预测准确率。** 我们使用 SCCAF 0.0.10 原作者的 `self_projection` 函数，以及 Seurat 的 RNA 数据层（24,789 个基因，来自公开表达量，按 10,000 缩放后取对数）。按默认分类器设置运行 L1 逻辑回归，以 1、2、3 为随机种子，将细胞按群分层，三次各取一半训练、一半测试，取三次测试准确率的平均值。每个群在每次训练集和测试集中都要有代表，73 种划分满足条件。P1 每次都正确预测了全部 249 个测试细胞。它的三群分别是 51 个 H7hESC 细胞、55 个 LatM（侧中胚层）细胞，以及其余 7 类注释合在一起的 392 个细胞。这个指标衡量的是表达数据对候选分群自身标签的预测能力。[SCCAF 原文](https://doi.org/10.1038/s41592-020-0825-9) · [软件版本](https://pypi.org/project/SCCAF/0.0.10/)
- **Silhouette 衡量原建图空间中的群间分离程度。** 取原 SNN 建图使用的前 10 个主成分，以欧氏距离计算每个细胞的标准轮廓宽度，对全部细胞求平均。单细胞群的轮廓宽度按定义取零。适用范围为 2 至 497 群，共 974 种划分。[原始主成分坐标](hesc-pca.csv) · [R 实现](https://stat.ethz.ch/R-manual/R-devel/library/cluster/html/silhouette.html) · [Rousseeuw，1987](https://doi.org/10.1016/0377-0427%2887%2990125-7)
- **ARI 衡量与已有 9 类注释的吻合度。** 将每种划分与原始参考类别比较，计算调整兰德指数。**经典模块度**在原 SNN 图上统一按评分分辨率 1 计算。两者均覆盖全部 975 种划分。R 包以分数形式保存精确的经典模块度。[数据来源](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE85066)

## 复现评分的步骤

[安装 R 版 MML](../../README.zh-CN.md)，下载本仓库，在 `docs/hesc` 目录运行以下命令。MML 0.3.1.9080 随包提供的 HESC 图和分群标签与原分析使用的文件完全一致。标签矩阵的每一列对应一种划分，给出所有细胞在该划分中的群标签。[数据读取脚本](hesc_data.R)会逐一核对所用文件的 SHA-256 校验值。

### 在本机重算平均轮廓系数

安装 R 包 `cluster` 后，运行以下命令。

```sh
Rscript score_silhouette.R hesc-pca.csv silhouette_scores.csv
```

按 `partition` 匹配两张表，比较输出的 `mean_silhouette_width` 和原表的 `silhouette_mean`。使用 MML 0.3.1.9080 复算时，974 个有效得分的绝对差均小于 10⁻¹²。P975 中所有细胞都单独成群，两张表的这一项都留空。

### 用表达数据重算 ROGUE 和 SCCAF

准备脚本会下载并核对这两项指标所需的原始表达数据。[HESC 表达对象](https://github.com/BioinfoCenterSYSMH/SUN-Project/blob/fce0623bb02f3e6292a9421c0af23acfc6a0abc7/data/hesc_demo.rda)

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

评分 CSV 每行是一种划分。得分留空时，状态列记录该指标的适用条件。`sccaf_correct_seed*` 三列分别记录每次 249 个测试细胞中预测正确的数量。`first_r_lower` 是该划分首次出现区间的精确下端点，`first_r_included` 标记在该端点能否取得该划分。

[原分析所用的 R 包（v0.3.0）](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/tag/v0.3.0)

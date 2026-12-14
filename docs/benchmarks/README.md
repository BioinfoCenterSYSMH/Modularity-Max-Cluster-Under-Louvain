# MML runtime · MML 运行时间

[English overview](../../README.md#proofs-and-runtime) · [中文概览](../../README.zh-CN.md#数学证明与运行时间) · [Download the summary data · 下载汇总数据](means_sd.tsv)

We used Simple Louvain with eight workers on subsamples from the [fibroblast atlas of Buechler et al.](https://doi.org/10.1038/s41586-021-03549-5). For each sample size, we measured all four settings on the same five prebuilt Jaccard SNN graphs (`k = 20`). Times start after graph loading. Each entry below is the mean in seconds. The TSV includes the sample standard deviations.

使用 [Buechler 等人的成纤维细胞图谱](https://doi.org/10.1038/s41586-021-03549-5)进行抽样，采用 Simple Louvain 和 8 个工作线程。每种规模预先构建 5 张 Jaccard SNN 图（`k = 20`），每张图都测试表中四种设置，从图载入后开始计时。表内为平均秒数，汇总文件另列样本标准差。

| Cells · 细胞数 | Full range · 全范围 | Full range, ≤101 clusters · 全范围至多 101 群 | [0, 15] | [0, 1] |
| ---: | ---: | ---: | ---: | ---: |
| 1,000 | 2.66 | 2.45 | 1.54 | 0.17 |
| 5,000 | 157.08 | 104.73 | 17.44 | 1.25 |
| 10,000 | 1,235.36 | 565.70 | 60.97 | 5.94 |
| 20,000 | 3,216.63 | 842.03 | 176.32 | 24.24 |
| 40,000 | 20,419.65 | 3,937.41 | 1,109.39 | 151.34 |

All settings except the second measurement column retain every cluster count. In R, use `max_clusters = Inf` for those runs and `max_clusters = 101L` for the second. Set `r_max` to `Inf`, `Inf`, `15` or `1` respectively. The quadratic curves summarize the measurements over this range. The dashed curve is an exponential reference. The [mathematical proof](../MATHEMATICAL_PROOF.md) gives an independent worst-case bound.

四列计时的 `r_max` 依次为 `Inf`、`Inf`、`15`、`1`。只有第二列计时设置了 `max_clusters = 101L`，其余三列均使用 `max_clusters = Inf`。图中二次曲线用于描述实测区间内的变化，虚线是指数增长的参照。[数学证明](../MATHEMATICAL_PROOF.md)单独给出最坏情况下的上界。

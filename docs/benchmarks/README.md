# MML runtime · MML 运行时间

[English overview](../../README.md#proofs-and-runtime) · [中文概览](../../README.zh-CN.md#数学证明与运行时间) · [Download the summary data · 下载汇总数据](means_sd.tsv)

We used Simple Louvain with eight workers on subsamples from the [fibroblast atlas of Buechler et al.](https://doi.org/10.1038/s41586-021-03549-5). For each sample size, we measured all four settings on the same five prebuilt Jaccard SNN graphs (`k = 20`). Times start after graph loading. Each entry below is the mean in seconds. The TSV includes the sample standard deviations.

我们从 [Buechler 等人的成纤维细胞图谱](https://doi.org/10.1038/s41586-021-03549-5)中抽取细胞，用 8 个工作线程运行 Simple Louvain。表中每个样本量都对应 5 张预先建好的 Jaccard SNN 图（`k = 20`）。每张图都用下面四种设置各测一次，等图载入后才开始计时。表中列出的是平均用时，单位为秒。汇总文件里还列出了样本标准差。

| Cells · 细胞数 | Full range · 全范围 | Full range, ≤101 clusters · 全范围，最多 101 群 | [0, 15] | [0, 1] |
| ---: | ---: | ---: | ---: | ---: |
| 1,000 | 2.66 | 2.45 | 1.54 | 0.17 |
| 5,000 | 157.08 | 104.73 | 17.44 | 1.25 |
| 10,000 | 1,235.36 | 565.70 | 60.97 | 5.94 |
| 20,000 | 3,216.63 | 842.03 | 176.32 | 24.24 |
| 40,000 | 20,419.65 | 3,937.41 | 1,109.39 | 151.34 |

All settings except the second measurement column retain every cluster count. In R, use `max_clusters = Inf` for those runs and `max_clusters = 101L` for the second. Set `r_max` to `Inf`, `Inf`, `15` or `1` respectively. The quadratic curves summarize the measurements over this range. The dashed curve is an exponential reference. The [mathematical proof](../MATHEMATICAL_PROOF.md) gives an independent worst-case bound.

如果想用 R 试试这四种设置，按表格从左到右的顺序，把 `r_max` 分别设为 `Inf`、`Inf`、`15` 和 `1`。只有第二种设置限制了群数，用 `max_clusters = 101L`，其余三种都用 `max_clusters = Inf`。图中的二次曲线是用实测数据拟合的，方便你看出细胞数增加时，运行时间怎么变。虚线表示指数增长，供对照。至于最坏情况下的计算量上界，详见[数学证明](../MATHEMATICAL_PROOF.md)。

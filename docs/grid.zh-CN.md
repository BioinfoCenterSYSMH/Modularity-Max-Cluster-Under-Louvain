# 分辨率网格漏掉了哪些分群？

[返回首页](../README.zh-CN.md) · [English](grid.md)

我们用[人胚胎干细胞分化研究](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE85066)中的 498 个细胞做个比较。建图时，我们给每个细胞找了 20 个近邻。R 包和 Python 包里都有这张 Jaccard SNN 图。下面固定这张图，用 Simple Louvain 分群，不设群数上限，只改变分辨率。同一次运行中，每个编号对应一种分群方案。

| 分辨率怎么选 | 找到几种方案 | 具体结果 |
| --- | ---: | --- |
| 0.1, 0.2, …, 1 | 1 | 试了 10 个分辨率，得到的都是 P6 |
| 0.05, 0.10, …, 1 | 2 | 1 次得到 P5，另外 19 次都得到 P6 |
| [0, 1] | 6 | P1–P6 |
| [0, ∞) | 975 | 共 992 个区间，同一种方案可能出现在多个区间里 |

前两种做法都没试过分辨率 0。补上这个值，还能找到 P1。可为什么还是找不到分成五群的 P3 呢？它只出现在一个很窄的区间里，大约从 0.0107622 到 0.0148581，包含左端点，不包含右端点。两次扫描试的第一个分辨率，就已经比这个区间的上限高了。

再往高处试试。分辨率取 2.9 时，得到的是 P8，共九群。按调整兰德指数来比较，它和原研究的参考标签最吻合。[查看评分](hesc/methods.zh-CN.md)

## R

先看看分辨率不超过 1 时，每个区间对应哪种分群。再去掉上限，查一查总共有多少种方案，刚才提到的两种方案又分别在哪些区间出现。表里的端点都用分数表示。

```r
library(MML)
hesc <- VerifyLouvainExample("hesc")
full <- MMLResults(hesc)
limited <- EnumerateLouvain(hesc, graph = "RNA_snn", k = 20L,
                            weights = "jaccard", r_max = 1, max_clusters = Inf)
MMLResults(limited)$intervals
nrow(full$scores)
subset(full$intervals, partition %in% c("P3", "P8"))
```

## Python

想知道某个分辨率会得到哪种分群，可以查一查它落在哪个区间里。如果正好落在端点上，就要看这个端点是否算在区间内。下面用分数做比较，避免四舍五入影响判断。

```python
from fractions import Fraction
from mml_clustering import verify_example

fit = verify_example("hesc")
rows = list(fit.intervals.itertuples())

def at(r):
    for row in rows:
        lo = Fraction(row.lower)
        hi = Fraction(row.upper) if row.upper != "Inf" else float("inf")
        if (r > lo or (r == lo and row.lower_closed)) and (
            r < hi or (r == hi and row.upper_closed)
        ):
            return row.partition
    raise ValueError(r)

for n in (10, 20):
    print(sorted({at(Fraction(i, n)) for i in range(1, n + 1)}))

print(at(Fraction("0.012")), at(Fraction("2.9")))
print({x.partition for x in rows if Fraction(x.lower) < 1} | {at(1)})
print(len(fit.scores), len(fit.intervals))
```

每次运行都会给方案重新编号。这里的 P8 指的是把这 498 个细胞分成九群的方案。另一个例子只有 10 个细胞，那里的 P8 分成五群，只有分辨率恰好等于 45/17 时才会出现。

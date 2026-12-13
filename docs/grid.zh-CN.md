# 分辨率网格漏掉了哪些分群？

[返回首页](../README.zh-CN.md) · [English](grid.md)

两种语言的包都自带同一张图。它来自[人胚胎干细胞分化研究](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE85066)，包含 498 个细胞，使用 20 个近邻构建 Jaccard SNN 图。下面用 Simple Louvain 运行，不限制群数。同一次运行中，每个方案编号对应一套细胞归属。

| 搜索方式 | 不同方案 | 结果 |
| --- | ---: | --- |
| 0.1, 0.2, …, 1 | 1 | 10 个位置全是 P6 |
| 0.05, 0.10, …, 1 | 2 | P5 出现 1 次，P6 出现 19 次 |
| [0, 1] | 6 | P1–P6 |
| [0, ∞) | 975 | 992 段区间，部分方案会重复出现 |

两次扫描都从第一个正步长开始。补测 0 可以多找到 P1。两次都漏掉的 P3 有五群，它只出现在约 0.0107622 到 0.0148581 之间，含左端点、不含右端点。分辨率为 2.9 时得到九群的 P8，它与参考标签的调整兰德指数最高。[查看评分](hesc/methods.zh-CN.md)

## R

比较到 1 为止的完整区间表和不设上限的搜索结果。区间端点用分数表示。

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

查找每个网格点属于哪一段区间。闭端点属于该区间。下面用分数比较，以保留精确的边界。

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

方案编号只在本次运行中有效。这里的 P8 属于 498 个细胞的例子。另一个 10 细胞示例中的 P8 有五群，只在 45/17 出现。

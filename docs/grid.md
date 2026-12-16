# Which clusterings did the grid miss?

[Home](../README.md) · [简体中文](grid.zh-CN.md)

The [human embryonic stem cell differentiation study](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE85066) supplies 498 cells. Both packages include the same Jaccard SNN graph with 20 neighbors. We used Simple Louvain with no cluster cap. Each partition ID identifies one set of cell memberships in this run.

| Search | Distinct results | What the search found |
| --- | ---: | --- |
| 0.1, 0.2, …, 1 | 1 | P6 at all ten values |
| 0.05, 0.10, …, 1 | 2 | P5 once and P6 at the other 19 values |
| [0, 1] | 6 | P1–P6 |
| [0, ∞) | 975 | 992 intervals, including repeated results |

Both grids begin at their first positive step. Adding zero also finds P1. Neither grid reaches P3, a five-cluster result that holds from about 0.0107622 up to, but excluding, 0.0148581. At 2.9 the graph yields P8, the nine-cluster result with the highest adjusted Rand index against the reference labels. [Inspect the scores](hesc/methods.md)

## R

Compare the complete interval table through 1 with the unrestricted search. Endpoints are stored as fractions.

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

Read the exact interval containing each grid point. A closed endpoint belongs to the interval. Using fractions keeps the comparisons exact.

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

Partition IDs are local to a dataset and a run. P8 here belongs to the 498-cell example. In the separate ten-cell example P8 has five clusters and occurs only at 45/17.

# MML 0.3.1.9062 engineering build

**English** · [简体中文](README.zh-CN.md)

This candidate builds directly on 9058. It keeps the same search domain, tie rules and outputs. When a cell moves, the Simple engine still informs every neighbour in the original order and applies the full edge weight. It now looks up the edge in the neighbour's own integer units only when that neighbour has a valid cache that may accept the update. If the optional index cannot be allocated, the earlier traversal handles the move.

In a diagnostic sample on the Özel graph, only 154,764 of 2,378,476 neighbour notifications reached a valid cache. On the same single-core Windows workload, handling 192 branch endpoints after the first took 10.69 seconds in the prototype and 12.46 seconds in 9058. The exact boundaries and memberships of all 42,810 cells in the largest component matched at all 193 endpoints. On the independent complete intervals [59.30, 59.31] and [350, 350.02], all four output tables matched. These measurements cover the stated windows.

The frozen 9062 source package recovered the same 2,796 partitions and 2,882 intervals on the 1,000-cell reference graph with one and ten workers. It passed 42 direct graph cases and 608 boundary tests. Dedicated tests covered both widths of the reverse-edge index, cache invalidation, and fallback after an injected allocation failure.
### Additional checks

The frozen reference also matched with 2, 4 and 16 workers, including the exact scores and recommended resolution. All four tables in the held-out Özel interval [1000, 1000.25] and five separately queried boundary points matched 9058. With the optimization enabled or disabled, 15 native tests on graphs that use 128-bit integers reproduced the same results. The Windows R 4.6.0 source check completed with status OK. A fresh installation of the Windows binary reproduced the 1,000-cell four-table reference with ten workers.
### Linux timing on the full Özel input graph

Compared with a freshly measured 9058 on the same hardware, average single-core time for the 192 endpoints after the first fell from **33.54 to 28.07 seconds** (16.3% shorter). All 193 ordered endpoints, their open or closed boundaries and the memberships of the 42,810 cells in the largest component matched. Both versions performed 16,147,508 visits and 1,789,655 moves per run. The mean time for enumerating the complete [0, 0.5] interval on ten cores fell from **19.78 to 16.66 seconds** (15.7% shorter), with the same 55 partitions and 57 intervals. Both paired runs were faster on both workloads. The complete [59.30, 59.31] interval improved by about 4%; the two higher windows gave similar times. All 20 runs across the five workloads matched their frozen references. These results establish a speedup for the measured workloads; full-domain elapsed time remains unmeasured.

### Installation

```r
remotes::install_github("BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain",
  ref = "pending/mml-9048", subdir = "pending/9062/MML", upgrade = "never")
stopifnot(as.character(utils::packageVersion("MML")) == "0.3.1.9062")
```

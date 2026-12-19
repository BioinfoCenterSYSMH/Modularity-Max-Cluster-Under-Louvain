# Tests of memory-aware enumeration

**English** · [简体中文](README.zh-CN.md) · [Install MML](../README.md)

Each timed setting below was run once. Wall times depend on other work on the machine. We checked the entire partition table, exact interval endpoints and ownership, scores and recommendation. A change of storage may change when the table is read. Disk timings exclude subsequent full readback unless stated.

## Windows R tests

NormalFibro replicate 1 uses the same graph in each comparison, strict Jaccard weights with k = 20, Simple Louvain, all nonnegative resolutions and all cluster counts. BLAS and OpenMP were limited to one thread. The graphs with 1,000 and 5,000 cells have 45,159 and 218,949 undirected edges.

- [1,000 cells](windows-1000.json). The final Windows package produced 2,796 partitions and 2,882 intervals in memory and on disk, on one and four workers. All 2,796,000 assignments in each run matched 9080. With four workers the 9081 calls took 6.24 s in memory and 6.48 s on disk. The process peaks through return were 285.16 and 282.49 MiB.
- [5,000 cells](windows-5000.json). With four workers and a 900 MiB software budget, 9081 used 33 disk tiles without a retry. Peak working set fell from 794.46 MiB in 9080 to 399.93 MiB. The call took 278.42 s versus 247.39 s in 9080. Reading all columns in 284 batches took another 2.30 s. All 90,735,000 assignments across 18,147 partitions and all 18,296 intervals matched. The estimated in-memory scenario was 1,783 MiB. The old run itself peaked below 900 MiB, so the planner was conservative on this graph.
- [Early candidate](first-attempt-5000.json). That build first retried an oversized tile on one worker. It took 490.89 s with six retries and three subdivisions. The final version splits immediately on a column-budget exception and reduces workers on a working-memory exception. Its initial plan also leaves more room for variation between tiles.
- [Changing budget](dynamic.json). The process allowance above current RSS fell from 600 to 66 MiB and then recovered. The six completed tiles used 4, 1, 1, 4, 4 and 4 native workers. [Timing history](timing-input.json) led to [four workers in RAM](history.json) when memory was available.
- [Deliberate overload](autotile.json). A 4 MiB result allowance and no initial cuts forced six subdivisions. Retries fell from [12](first-attempt-4MiB.json) to 6. The final search spent 11.00 of 17.87 s in failed attempts. Automatic initial cuts are preferable to this stress setting.

[The synthetic graph](pairs.json) has 6,000 disjoint pairs, with integer weights 1 through 6,000. A pair of weight w stays together exactly when r is below 36,006,000/w. [An independent check](theory.R) verified all 6,001 solutions, 72,012,000 labels and every exact score. The 512 MiB software budget reduced peak working set by 38.8% compared with the same candidate in RAM. Time including startup and serialization rose from 4.22 to 5.14 s. Use [wide.R](wide.R) in a fresh output directory with arguments for the R library, package version, output directory and budget. Set BLAS and OpenMP threads to one. Then pass the R library and output directory to `theory.R`.

[Seurat](seurat.tsv) covered 20 small graphs and 66 settings, each on one and two threads. All 132 runs matched 9080 on seven fields including raw output, queries and query labels. The checks included 30 isolated intervals and 1,296 queries. Run [check-seurat.R](check-seurat.R) in a fresh directory with `9080` and the old R library path, then `9081` and the new library path. [R CMD check](R-check.txt) passed all 17 test scripts. The package tests also cover checkpoint recovery, missing or damaged result files and empty outputs.

## Linux R tests

[Measurements](linux.tsv) · [Equality checks](linux-equality.tsv) · [Per-tile records](linux-tiles.tsv)

The final R source passed [seven comparisons](linux-verified.json) against saved 9080 results. The 1,000-cell full search selected RAM in a 6 GiB container and disk in a 400 MiB container with no extra swap. The calls took 5.092 and 5.905 s. The latter peaked at 280.70 MiB in the process and 282.62 MiB in the container. The changing-budget test again used 4, 1, 1, 4, 4 and 4 workers. With a 4 MiB result allowance and no initial cuts, all six retries immediately subdivided a tile. The final seven tiles all used four workers.

On 5,000 cells, the server test covered resolutions 0 through 15 inclusive. Automatic and disk output took 25.714 and 25.722 s. The corresponding process peaks were 456.92 and 423.21 MiB. Both matched the 2,346 partitions and 2,455 intervals in the reference, including 11,730,000 cell assignments. The original timing queue continued independently.

## Python on Windows

All [12 tests](Python-tests.txt) passed with the installed Windows wheel. [Five full runs](../python/validation/memory-observation.tsv) on the 1,000-cell graph matched each other. A 96 MiB additional budget led to two workers and seven disk tiles in 7.41 s. A 64 MiB budget led to one worker and 257 tiles in 39.89 s. With 1,024 MiB and previous measurements the planner selected two workers in RAM and completed in 6.52 s. The offline Linux image lacked the Python scientific dependencies. Linux validation covered the R package.

[Build identity](build.json) binds the tests to the supplied packages. Graph sizes and timing results describe these particular runs. Different graphs may produce many more partitions at the same cell count.

# MML Beta 13 benchmark · Beta 13 性能验证

## English

MML Beta 13 enumerated the full Simple Louvain path of a **10,000-cell** healthy fibroblast SNN in **585.11 seconds** with four worker threads. The graph contained 412,849 undirected non-self edges. The run returned **38,805 distinct partitions across 38,986 intervals**. Validation checked coverage from zero to infinity, exact ownership of adjacent endpoints and all cell identifiers. An independent calculation on the input graph reproduced the reported maximum classical modularity of 0.8153139772 (15 clusters).

On a separately sampled **5,000-cell** graph with 218,949 edges, Beta 13 took **230.04 s with two workers, 123.66 s with four and 91.79 s with six**. Each run reproduced the archived 18,147 partitions, 18,296 intervals, endpoint ownership, exact scores and recommendations. A second four-worker run took 122.83 s.

Both graphs used the first frozen replicate at their respective sizes and the same graph-building settings. Timings cover a complete call to `EnumerateLouvain()` on a prebuilt Seurat graph on Windows, Intel i7-13700K, R 4.6.0. The tests used default adaptive initial cuts, strict Jaccard weights, `k=20`, `r_max=Inf` and `max_clusters=Inf`. Loading the input, saving the output and verification were timed separately from the public call. Each time above is one observed run.

Beta 12 used fixed initial cuts and the same dynamic branch scheduler. Its 5,000-cell times were 221.65, 121.77 and 92.00 s at two, four and six workers. Beta 11, which assigned whole initial intervals to workers, took 431.56 s with four workers. Dynamic branch sharing accounted for the larger observed improvement.

## 简体中文

MML Beta 13 使用四个工作线程，在 **585.11 秒**内完成 **10,000 个健康成纤维细胞**的 Simple Louvain 全路径枚举。输入 SNN 图含 412,849 条无向非自环边，得到 **38,805 种不同划分、38,986 个区间**。核验覆盖从零到无穷大的区间连续性、相邻区间端点的精确归属和全部细胞标识。根据原图独立复算得到最高经典模块度 0.8153139772，对应 15 群。

独立抽样的 **5,000 细胞图**含 218,949 条边。Beta 13 的两线程耗时 **230.04 秒**，四线程 **123.66 秒**，六线程 **91.79 秒**。三次运行的 18,147 种划分、18,296 个区间、端点归属、精确评分和推荐结果都与冻结参照一致。四线程再次运行用时 122.83 秒。

两张图分别取相应规模的第一份冻结重复，采用相同的建图参数。测试在 Windows、Intel i7-13700K、R 4.6.0 上运行，计时覆盖以已建好的 Seurat 图为输入的整次 `EnumerateLouvain()` 调用。采用默认自适应初始切点、严格 Jaccard 权重、`k=20`、`r_max=Inf`、`max_clusters=Inf`。读取输入、保存结果和结果核验在调用计时之外完成。列出的每个时间都是一次实测值。

Beta 12 使用固定初始切点和相同的动态分支调度。它在 5,000 细胞上的两、四、六线程耗时依次为 221.65、121.77、92.00 秒。Beta 11 按完整初始区间分配任务，四线程耗时 431.56 秒。本次比较中，较大的提速来自动态分支调度。

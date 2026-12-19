# Windows preview validation · Windows 预览验证

## Python 0.3.1b15

The installed Windows x64 wheel passed all 21 test groups. New checks cover the isolated 45/17 resolution and its neighbours at a distance of 10⁻¹⁰⁰, finite upper limits 1e−5000 and 1e5000, altered records, injected memory pressure, and changes in worker count. The tests leave Python's global integer conversion settings unchanged. See [build digests](b15-sources.tsv) and [local measurements](b15-runs.tsv).

The two graph sizes use the first NormalFibro sample at each size and strict Jaccard weights with k = 20. They retain all group counts. The 1,000-cell case covers all nonnegative resolutions with at most two worker threads. The 20,000-cell case covers the entire closed interval [0,1] with at most four workers. Both compare every partition, exact interval and closure, classic modularity and recommendation to b14. An independent calculation on the 773,743 edges of the larger graph also recovered each of the 468 exact modularities.

Each row is one complete invocation. The b14 rows are earlier observations on the same computer. The machine's load and cached files can affect timings. Extra RSS for the 1,000-cell case comes from the package's sampler. For 20,000 cells we separately sampled Python plus the worker process at 100 ms intervals and subtracted Python's starting RSS. Samples may miss transient peaks. The budget refers to extra working memory. The Windows child guard limits committed memory. No Linux runtime or stress test is claimed here.

Windows x64 安装包通过全部 21 组测试。新增测试覆盖孤立临界点 45/17 和相距 10⁻¹⁰⁰ 的左右两点、有限上限 1e−5000 和 1e5000、受损记录、模拟内存不足及线程调整。Python 的全局整数转换配置保持不变。见[构建校验值](b15-sources.tsv)与[本地测量](b15-runs.tsv)。

两张图均使用 NormalFibro 对应规模的第一次抽样，k = 20，采用严格 Jaccard 边权，群数不限。1,000 个细胞覆盖全部非负分辨率，最多两个工作线程。20,000 个细胞覆盖完整闭区间 [0,1]，最多四个工作线程。两张图均与 b14 逐项比较全部细胞归属、精确端点及开闭、经典模块度和推荐结果。另从大图 773,743 条无向边独立复算 468 个精确模块度。

每行是一次完整调用。b14 行来自同一台电脑此前的测量，系统负载和文件缓存会影响耗时。1,000 细胞的额外常驻内存由包内监测器估计。20,000 细胞另用独立监测器每 100 毫秒采样 Python 与工作进程的常驻内存之和，再扣除调用前 Python 已占用的部分。采样可能遗漏瞬时峰值。预算指新增工作内存，Windows 子进程限制针对提交量。这里报告 Windows 测试结果。

## Python 0.3.1b14

The Windows x64 wheel passed 12 test groups, including the six groups inherited from the previous release. The new tests compare the memory and disk paths for every cell label, exact endpoint and closure, score and recommendation. They also check the isolated resolution 45/17, the 498-cell HESC graph with 975 distinct partitions across 992 intervals, a simulated worker allocation failure followed by exact subdivision, and the parent cgroup quota reader using simulated Linux files. The Windows tests do not validate Linux limit enforcement.

The [source digests](memory-sources.tsv) refer to this build. The [Windows observation](memory-observation.tsv) uses the first NormalFibro 1,000-cell graph, 45,159 undirected non-diagonal edges, k = 20, strict Jaccard encoding, all nonnegative resolutions and no group count limit. Wall time includes the Python call. Each row is one observation. The sampled peak estimates additional RSS from Python plus the child. The budget is in MiB of extra working memory. The guard on the child uses Windows committed memory. The final run selects from the preceding completed measurements. Every membership, exact endpoint and closure, score and recommendation agrees with the one-worker in-memory run, including the tables reopened from disk.

Windows x64 安装包通过 12 组测试，包含原有 6 组。新增测试逐项比较内存和磁盘模式的细胞归属、精确区间端点与开闭、分数和推荐结果。还核对了孤立点 45/17、HESC 498 个细胞的 975 种划分和 992 段区间，模拟工作进程内存不足后精确细分，并用模拟的 Linux 文件检查上级 cgroup 配额读取。Linux 限额的实际执行仍需在对应系统验证。

[源码校验值](memory-sources.tsv)对应本次构建。[Windows 实测](memory-observation.tsv)使用 NormalFibro 第一次抽取的 1,000 个细胞、45,159 条无向非自环边，k = 20，严格 Jaccard 边权，全分辨率，群数不限。每行是一次 Python 完整调用。额外内存预算单位为 MiB。采样值估计 Python 的新增常驻内存与子进程常驻内存之和，子进程保护使用 Windows 提交量。最后一行依据之前已完成的测量选择计算方案。每次返回的四张表及重新打开的磁盘结果均与单线程内存模式精确一致。

## Earlier release · 旧版

Run `python -m unittest discover -s tests -v` against the installed wheel. The ten-cell and 498-cell HESC fixtures check every membership, exact interval, classical modularity and recommendation against frozen R outputs. The planner is checked against an independent R Beta 13 run, including the exact cuts, threshold samples and counts in each initial interval. Additional tests cover manual and single-root scheduling, all three Seurat engines, weight projection and AnnData persistence. The R and adapted native file hashes are listed in `kernel-sources.tsv`.

安装 wheel 后运行 `python -m unittest discover -s tests -v`。10 细胞与 498 细胞 HESC 示例向冻结的 R 结果核对每种分群的归属、精确端点、经典模块度和推荐结果。预分配单独核对 R Beta 13 生成的分割点、抽取的阈值数以及各初始区间的事件数。其余测试覆盖手动分割、从一个区间启动、Seurat 的三种优化器、权重投影与 AnnData 写盘重读。R 核心和 Python 适配文件的哈希值记录在 `kernel-sources.tsv`。

# MML 根据分辨率范围安排内存和线程

[English](README.md) · **简体中文** · R 0.3.1.9082 · Python 0.3.1b15 · 待更新版

**建议先用 `storage="auto"`，再设定最多使用多少个线程。** 同一张图，搜索一小段分辨率时，结果可能全部装进内存。搜索全域时，单是细胞群号就可能占几 GiB。MML 会根据图、搜索范围和剩余内存安排计算，保留你指定的精确端点和群数上限。

在 Linux 服务器的 8 个物理核上，2 万细胞全域不限群搜索用时 **57.47 分钟**，上版为 67.97 分钟。新版 79 个分片全部一次完成。只搜 0 到 1 时，3 GiB 容器内用时 45.75 秒。服务器各条件每版各测一次。

[实测速度、内存和边界测试](validation/README.zh-CN.md) · [文件校验值](SHA256.json)

| 环境 | 安装包 | 源码 |
| --- | --- | --- |
| Windows x64，R 4.6 | [R 安装包](downloads/MML_0.3.1.9082.zip) | [R 源码](downloads/MML_0.3.1.9082.tar.gz) |
| Windows x64，Python 3.10 及以上 | [Wheel](downloads/mml_clustering-0.3.1b15-py3-none-win_amd64.whl) | [Python 源码](downloads/mml_clustering-0.3.1b15.tar.gz) |

## R 设置的是整个进程的内存预算

安装 [R 依赖包](MML/DESCRIPTION) 后，在下载目录运行 `install.packages("MML_0.3.1.9082.zip", repos = NULL, type = "win.binary")`。下面的例子搜索从 0 到 1 的闭区间，保留所有群数。实际分析时将示例对象换成含有 SNN 图的 Seurat 对象。

```r
library(MML)
obj <- VerifyLouvainExample("ten_cells")
plan <- MMLMemoryPlan(obj, workers = 4L, r_max = 1, memory_limit_mb = 2048)
plan[c("storage", "workers", "estimated_columns", "budget_mb")]
obj <- EnumerateLouvain(obj, workers = 4L, r_max = 1, max_clusters = Inf,
                         storage = "auto", memory_limit_mb = 2048,
                         output_dir = "mml-results")
out <- MMLResults(obj)
out$settings$storage
out$settings$memory_plan
MMLReadPartitions(out, partitions = 1L, memory_limit_mb = 2048)
```

- 搜索全部非负分辨率时，设 `r_max = Inf`。默认最多保留 101 个群。同样的群数可以对应许多种分法。
- 单独预估时，填入与正式计算相同的有效分辨率上限。`EnumerateLouvain` 会自行规划。可用额度会变化时，`memory_limit_mb` 可以接收一个返回当前总预算的函数，单位为 MiB。内核运行时抽查内存，写盘时每片重新安排。结果中分别记录最初计划和实际存储方式。自动模式下，内存搜索达到预算后可以转为写盘重新计算。
- 用[历史记录](MML/man/MMLMemoryPlan.Rd)辅助选择时，应使用同一台机器、同一张图、相同搜索条件下的实测值。可加上 `r_max` 区分不同范围。程序比较各配置的耗时中位数，用各自最大的实测内存增量核查余量。历史最快的方案仍要通过当前资源检查。
- R 的 Simple、Seurat Louvain 1 和 2、Leiden 4 都可以把分群表写到磁盘。保存时要保留原位置的索引和二进制文件。若未指定长期输出目录，临时文件会随会话结束而失效。分数、区间和查询仍占内存。用 [MMLReadPartitions](MML/man/MMLReadPartitions.Rd) 每次读取少量列，读取时可以另设内存预算。
- **Simple** 长任务可用 `checkpoint_dir` 指定长期目录，保存已完成的区间，随后[更换线程数接续计算](MML/man/MMLResume.Rd)。已保存的分片边界保持不变。单片过大时，续跑可能需要提高预算。

## Python 设置的是新增内存预算

运行 `python -m pip install ./mml_clustering-0.3.1b15-py3-none-win_amd64.whl` 安装。Python 启动独立的计算进程。Simple 可以写盘，并在完成一片且实测余量充足时增加线程。Seurat Louvain 和 Leiden 使用内存。[Python 设置与示例](python/README.zh-CN.md)

```python
from mml_clustering import load_example, enumerate_louvain

g, cells, k = load_example("ten_cells")
out = enumerate_louvain(g, k=k, cell_names=cells, workers=4,
                        r_max="1", max_clusters=float("inf"),
                        memory_limit_mb=2048, storage="auto",
                        output_dir="mml-results")
print(out.settings["memory_plan"])
print(out.partitions["P1"])
```

## 程序怎样平衡速度和内存

每种划分要给每个细胞存一个整数群号。若有 `n` 个细胞、`P` 种划分，单份群号表约需 `4 × n × P` 字节。对有边的图，Simple 从零搜到有限的正上限时，R 和 Python 的初始估计都是 `5 × min(n, 向上取整(√n) + 向上取整(r_max × 平均度))`。全域先按 `5n` 种估计。这个数字只用于安排计算。实际分群方案可能更多，也可能更少。

R 在自动写盘时把低分辨率切得更细，高分辨率尾部切得更宽。如果图中只有孤立节点和互相独立的细胞对，程序可以直接数出不同的边权有几种。每个切点只交给一片负责，闭区间的最右端点还可以单独成片。所有分片都在原图上按同样规则精确计算。

这些预算用于运行规划。内存突然减少、瞬时分配较大、索引过大、磁盘写满或进程被强制终止，仍可能中断任务。写盘适合大表，小表采用写盘模式可能增加开销。最快配置随数据和机器而变。

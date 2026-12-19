# MML 根据可用内存调整计算方式

[English](README.md) · **简体中文** · R 0.3.1.9081 · Python 0.3.1b14 · 待更新版

一张稀疏图也可能产生很大的分群表。假设有 `n` 个细胞和 `P` 种不同的划分，每个细胞在每种划分下都需要一个群号。单份表格约占 `4 × n × P` 字节。即使限制每种划分最多有 101 个群，也可能产生很多种划分。

建议保留默认的 `storage="auto"`，并给出长期保存结果的目录。MML 会估算图、线程和结果需要多少空间。结果较少时可以直接放在内存里，表格较大时可以写入磁盘，使用时再按列读取。分辨率范围和群数上限始终按用户的设置执行。

## 安装待更新版

| 环境 | 安装包 | 源码 |
| --- | --- | --- |
| Windows x64，R 4.6 | [R 安装包](downloads/MML_0.3.1.9081.zip) | [R 源码](downloads/MML_0.3.1.9081.tar.gz) |
| Windows x64，Python 3.10 及以上 | [Wheel](downloads/mml_clustering-0.3.1b14-py3-none-win_amd64.whl) | [Python 源码](downloads/mml_clustering-0.3.1b14.tar.gz) |

下载对应文件。在 Windows 下先安装 [R 依赖包](MML/DESCRIPTION)，然后在下载目录中运行 `install.packages("MML_0.3.1.9081.zip", repos=NULL, type="win.binary")`。Python 使用 `python -m pip install mml_clustering-0.3.1b14-py3-none-win_amd64.whl`。原有正式版本保留。[文件校验值](SHA256.json)

## 在 R 中使用

```r
library(MML)
obj <- VerifyLouvainExample("ten_cells")
plan <- MMLMemoryPlan(obj, workers = 4L)
plan[c("workers", "storage", "headroom_mb", "estimated_peak_mb")]
fit <- EnumerateLouvain(obj, graph = "RNA_snn", workers = 4L,
                        max_clusters = Inf, storage = "auto",
                        output_dir = "mml-results")
out <- MMLResults(fit)
out$settings$storage
MMLReadPartitions(out, "P1")
if (out$settings$storage == "disk") {
    print(out$settings$search_plan$allocation$tiles)
    saved <- readRDS(out$settings$index)
    print(MMLReadPartitions(saved, "P1"))
}
```

将 `obj` 换成自己的 Seurat 对象即可。示例保留全部群数，常规默认上限为 101 群。想在小图上试用磁盘读取，可指定 `storage="disk"`。R 的索引保存绝对路径，需要把数据文件留在原位置。省略 `output_dir` 时，R 会使用会话结束后会清理的临时目录。

- **设置预算。** R 的 `memory_limit_mb` 表示整个进程的内存预算，包含已经载入的对象。默认读取环境中可见的限制，并另行检查 R 向量堆。预算可以是固定数值，也可以是每次返回当前总额度的无参数函数，单位为 MiB。磁盘模式下每片开算前重新检查，`workers` 是线程上限。
- **参考以往计时。** `history` 可传入在同一台机器、同一张图、相同算法设置和分辨率范围下的计时表。每行填写存储方式 `storage`、线程数 `workers`、耗时秒数 `elapsed` 和相对运行前增加的峰值内存 `extra_mb`。程序检查每种配置的内存估算和实测最大增量，在满足预算的配置中选择耗时中位数最短的一种。首次运行根据图规模、线程开销和预计列数安排计算，规划时预留 20% 的空间。
- **读取大表。** R 的 Simple、Seurat Louvain 算法 1 和 2、Leiden 算法 4 都支持将细胞归属写盘。保留原始分群时可用 `MMLReadPartitions(out, raw=TRUE, partitions=1L)` 读取第一种原始分群。评分、查询和区间信息留在内存中。一次读取所有列仍需容纳整张表。
- **断点续跑。** Simple 可以通过 `checkpoint_dir` 指定新的持久目录。重复原调用可将结果放回 Seurat 对象。用 `MMLResume` 续跑时可以调整线程数、预算和存储方式。已确定的断点区间保持不变。若单片过大，可以提高预算，或从新目录开始并增加分片数。[断点接口](MML/man/MMLResume.Rd)

## 在 Python 中使用

```python
from mml_clustering import load_example, enumerate_louvain, open_result

g, cells, k = load_example("ten_cells")
out = enumerate_louvain(g, k=k, cell_names=cells, workers=4,
                        max_clusters=float("inf"), output_dir="mml-results")
print(out.settings["memory_plan"])
if out.settings["storage"] == "disk":
    out = open_result(out.settings["disk_directory"])
print(out.partitions["P1"])
```

Python 的 `memory_limit_mb` 表示准备输入和计算所需的**新增内存预算**。Simple 支持磁盘映射读取。Seurat Louvain 和 Leiden 使用内存模式，可减少线程。将同一任务以往的 `settings["memory_plan"]` 字典组成列表传给 `history`，即可根据实测记录选择配置。[Python 使用与编译说明](python/README.zh-CN.md)

## 分片如何保留精确结果

Simple 根据抽样边的临界分辨率安排任务。R 还参考另一张 NormalFibro 重复抽样图的工作量分布。Python 可以参考历史分片的耗时和列数。这些估计只决定从哪里切分。假设要在 `c` 处将一片继续分成两片，左片处理小于 `c` 的部分，右片从 `c` 本身开始，并沿用原区间右端的开闭规则。每个分辨率都有唯一归属，只在切点出现的划分也会保留。各片使用相同的原图和评分规则。

程序按分辨率顺序合并磁盘结果。只有逐个细胞核实整列群号相同，才会沿用已有划分编号。相邻两段的分群相同且连接处没有缺口时，才会合并为一段。因此，群数筛选留下的空档会保留。精确经典模块度和推荐结果都使用合并后的编号。

## 实测表现

在 5,000 个 NormalFibro 细胞上使用 4 线程，R 版在 900 MiB 预算下自动用了 33 个磁盘分片。与 9080 相比，Windows 进程峰值从 794.46 降至 399.93 MiB，枚举耗时从 247.39 增至 278.42 秒。18,147 种划分、18,296 段区间完全一致。每种配置各测一次。

在 12,000 节点合成图上，Windows R 安装包在 512 MiB 软件预算下自动选择磁盘模式。进程峰值从 540.43 降至 330.70 MiB，含启动和存盘的总耗时从 4.22 增至 5.14 秒。全部 72,012,000 个群号与 9080 和独立公式一致。小图上的分片开销有时会超过节省的内存。[测试条件与结果](validation/README.zh-CN.md)

短时间的大额分配、系统负载突变或索引过大都可能使实际内存超过估计。内存模式触发保护时，自动模式可能从头改用磁盘计算。分片过小也会增加重算时间。首次分析新图时，最快配置仍需要估计。

# MML 0.3.1.9076 运行进度监控研究版

这个版本基于 9062。普通调用继续使用原算法；调用 `MMLMonitored()` 会把进度写入一个新目录。支持 Simple 引擎和它的群数上限。已有生产作业可以继续用原来的监控。

### 运行

```r
remotes::install_github("BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain",
  ref="pending/mml-9048", subdir="pending/9076/MML", upgrade="never")
result <- MML::MMLMonitored(obj, progress_dir="monitor-run01",
  graph="RNA_snn", k=20L, workers=4L, max_clusters=Inf, save_result=TRUE)
```

在另一个终端运行下面的命令。将第一行打印出的目录用于第二行。终端和覆盖图每十秒刷新一次。Python 3.9 或更新版本即可，安装 psutil 可在本机显示进程内存和两次采样之间的忙核数。Linux 已有 `mml_watch.py` 旁路监控的任务可以传 `--status /path/to/status.json` 取得整组内存和核占用。

```sh
Rscript -e 'cat(system.file("engineering", package="MML"))'
python "<engineering>/mml_watch.py" progress monitor-run01 --every 10 --html coverage.html --json progress.json
```

### 三种进度

- **分辨率覆盖**使用原生搜索已确认的区间。在请求的有限范围或单例尾部起点以内按长度统计。各必要计算分量都完成的部分才算入全图，已证明的尾部与群数上限直接解决的范围单独标出。孤立分辨率单独计数。即使长度已覆盖 100%，仍可能缺一个点。线性图用于读长度，第二张图用 log(1+r) 放大小分辨率区域；两张图共用同一个精确覆盖数。
- **初始任务完成数**只在本初始区间的全部分量及借给其他线程的工作完成并返回后增加。每个任务给出已覆盖/剩余范围、已上报的 CPU 秒数及等待领取的已登记子任务。工作线程的位置是最近上报的活动范围。搜索树以后还会出现新任务。监控向磁盘分批报告，因此显示的是截至最近一批的确认进度。初始任务均交账后还有全图合并、评分和输出。
- **剩余时间预测**使用可比较的已完成作业，结合已经产生的末端、细胞数和既往并行墙钟。CPU 工作量单独依据已经记账的枚举 CPU 秒数估计。算法允许预测进度回退。完成标志只在对象构造成功后写入，指定保存 RDS 时还要等文件写完。中断时保留覆盖记录，恢复计算请使用另行发布的 9074 检查点方案。

### 如何启用预测

默认只显示观测值。为同类数据、同一制图流程及硬件起一个标识，例如 `fibro-k20-hostA`。从至少两次完成的作业各导出一份参考，把各 JSON 数组拼成一个数组，然后传给当前作业。读程序检查版本、线程数、分辨率上限、群数上限、细胞数范围和历史结束时间。仅使用在本次任务启动之前已经完成的参考。生产者划定的数据类别和设备可比性仍需研究者核实。

```sh
python "<engineering>/mml_progress.py" earlier-run-1 --family fibro-k20-hostA --save-profile ref1.json
python "<engineering>/mml_progress.py" earlier-run-2 --family fibro-k20-hostA --save-profile ref2.json
python -c "import json; json.dump(json.load(open('ref1.json'))+json.load(open('ref2.json')),open('history.json','w'))"
python "<engineering>/mml_progress.py" monitor-run01 --family fibro-k20-hostA --history history.json --every 10
```

### 实测

在 HESC、10 细胞和两张不同抽样的 1,000 细胞图上以 1、4 个线程开关监控，实测结果和精确四表一致。两次开启、两次关闭的四次顺序为关、开、开、关。留出的成纤维细胞样本在 4 线程下关闭平均 4.675 秒、开启 4.700 秒；1 线程下分别为 17.285 和 17.960 秒。毫秒级玩具数据的测量受时钟粒度影响。首轮训练和后续留出实验另有完整记录。本次未测服务器全域监控开销。另有 1,000 细胞 1/10 线程、42 组端点和 608 组接缝的回归。

按真实墙钟的 10%、20%、40%、60%、80% 回看，每次只给模型当时已落盘的记录。三个数据类别各 1/4 线程、各两次留出运行，共 60 个预测位置。同类历史中剩余时间相对误差中位数 10.5%，给出的经验范围覆盖 57/60 个实际剩余时间。HESC 和十细胞是同图重跑，成纤维细胞使用另一次独立抽样。跨数据类别的实验中，给出预测的 36 个位置无一落在预测范围内。因此用户界面要求提供匹配的类别，缺少可比历史时显示暂不可估。本批经验范围不是对其他任务的置信保证。

另用 94 个已验收的服务器 NormalFibro 9017 任务做纯历史耗时对照。每次只看此前已经结束、来自其他图且规模与设置相同的运行。470 个位置中有足够依据给出 259 次预测，相对误差中位数 10.6%。这个实验没有使用单任务内部的进展，也不能校准 Özel 9062。

**真实回放示例。** 在留出的千细胞四线程任务实际经过 40% 时间时，分辨率长度覆盖 3.21%，初始任务完成 0/4。基于同类历史的时间进度估计为 37.8%，还需约 3.09 秒，经验范围 1.23–7.74 秒。三个数分别回答三个不同的问题。

**旧版读取。** 将 9062 旁路监控目录传给 `mml_progress.py`，它显示已有线程、阶段、末端数和资源数据。旧版没有记录完结区间，因此进度和 ETA 留空。机器重启或尾部未写完的日志都不能充当任务完成回执。

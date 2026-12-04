# MML 0.3.1.9074 支持 Simple 枚举中断后扩核续跑

本工程候选版沿用 9062 的选群和评分规则。默认调用继续在内存中完成。指定检查点目录后，每算完一段分辨率便保存一次。进程意外退出时，只需重算当时尚未写完的那一段。重新启动时可调整工作线程数；请向作业调度器分配相应的物理核。

```r
res <- EnumerateLouvain(obj, graph="RNA_snn", k=20L, max_clusters=Inf,
                        workers=4L, checkpoint_dir="run-checkpoints", checkpoint_parts=64L)
# 枚举期间在另一个 R 会话查询并请求暂停
MMLCheckpointStatus("run-checkpoints")
MMLPause("run-checkpoints")
# 旧写入进程结束、扩核配额到位后
path <- MMLResume("run-checkpoints", workers=10L)
```

要把完整结果放回 Seurat 对象，用相同输入和目录再次调用 EnumerateLouvain。中途暂停的初始调用返回状态，所以应另存原始对象。底层 MMLCheckpointStart 支持直接输入冻结的编码图及分辨率下限。每段保留输入标识、精确边界和 SHA-256 校验值。程序通过进程锁限制同时写入的会话，完成的分片在同一文件系统内原子改名。选择支持上述操作的专用存储，为磁盘分片和最终合并结果预留空间。进度计数表示已保存的区间数，各段用时有差别。最终合并也可在中断后重做。

在冻结的 1,000 细胞 NormalFibro 图上，分别实测了强制结束进程和主动暂停。在新进程中从 1 个线程扩到 10 个，得到 2,796 种划分和 2,882 段区间。四张结果表与冻结参考逐项一致。在 44,256 细胞的 Özel 原图上，一个完整窗口从 1 线程扩到 4 线程，复现全部 6 种分群及四张表。历史 9062 进程保持原有的内存线程池；另行完成并验证过的区间可以接入新运行。单凭遥测计数无法恢复旧进程的内存状态。本候选版的续跑入口支持 Simple 引擎。

### 安装

```r
remotes::install_github("BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain",
  ref = "pending/mml-9048", subdir = "pending/9074/MML", upgrade = "never")
stopifnot(as.character(utils::packageVersion("MML")) == "0.3.1.9074")
```

# MML 9077 可以暂停、换线程数并续跑

[English](README.md) · [R 源码包](downloads/MML_0.3.1.9077.1.tar.gz) · [Windows 安装包](downloads/MML_0.3.1.9077.1.zip)

这个 9077 构建的包版本是 **0.3.1.9077.1**。它保留 9077 把深层分叉交给空闲线程的调度方式，并整合 9074 已测试的断点功能。对 Simple Louvain 指定 `checkpoint_dir` 后，每完成一个分辨率片段，MML 就将结果和校验值写到磁盘。普通调用继续在内存中运行。

```r
library(MML)
ck <- "ozel-checkpoints"
out <- EnumerateLouvain(obj, graph="RNA_snn", k=30L, workers=10L,
                        max_clusters=Inf, r_max=Inf,
                        checkpoint_dir=ck, checkpoint_parts=512L)
```

首次运行使用一个新的持久化目录。查看进度或请求暂停时，在另一个 R 会话运行以下命令。暂停在当前片段写完后生效。

```r
s <- MMLCheckpointStatus(ck)
c(saved=s$committed, planned=s$planned)
MMLPause(ck)
```

原写入进程退出后，可以在有更多或更少核心的新会话中接着算。以下示例假设已获配 16 核。

```r
path <- MMLResume(ck, workers=16L)
```

恢复时会保留已经写入的完整片段。进程若突然退出，只需重算中断时尚未写完的那一片；如果当时在组装最终结果，则可从完整片段重新组装。不同片段耗时差异较大，已保存片段占比只反映保存进度。请为所有片段留足磁盘，为最终结果留足内存。若要把结果附回原 Seurat 对象，再用相同对象、参数和目录调用 `EnumerateLouvain()` 即可。每次只有一个进程能写同一目录。

**验证。** 1,000 个细胞的数据先用 1 个线程运行，分别在主动暂停和强制结束进程后，用 10 个线程接续。已写片段的哈希值和修改时间都没变。两次得到相同的 2,796 种划分和 2,882 个区间，四张结果表均与冻结参考一致。对 Özel 全部 44,256 个细胞，在分辨率 350 到 350.02 的窗口用 1 个线程开始、4 个线程恢复，六种划分的逐细胞归属、端点开闭、精确模块度和推荐结果也都与参考一致。[本机验证](validation/LOCAL-ACCEPTED.json)

旧 9062 作业没有写出这类断点。独立算完并通过输入、细胞顺序和精确边界核验的历史片段可以导入新任务。未写到磁盘的旧进度无法迁移。

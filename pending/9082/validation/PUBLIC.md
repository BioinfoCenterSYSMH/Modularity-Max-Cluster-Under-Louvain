# MML 0.3.1.9082 · Disk output and checkpoint compatibility

The Windows build passed all 90 comparisons on 45 synthetic graphs and resumed all 16 test checkpoints written by MML 0.3.1.9081. All checks used R 4.6.0 and the Simple engine. They cover correctness and file handling. They do not measure large-graph throughput or establish a maximum memory bound.

| Check | Outcome |
| --- | --- |
| Fresh starts and resumed results | 45 seeded graphs with 2–10 vertices, each checked with disk and in-memory assembly. All 90 matched a direct one-worker native run. |
| Upgrade from 9081 to 9082 | 16 seeded graphs with 6–12 vertices. The old process stopped after committing one or two tiles per graph. A new process completed all 139 planned tiles, including the original 24. |
| Worker changes on upgrade | Eight runs requested a change from one to two workers and eight requested two to one. Eight runs used disk assembly and eight used memory. |
| Original files | SHA-256 values for every existing checkpoint header, input and committed tile were unchanged after the upgrade. |
| Error handling | Four regression suites passed, including truncated files, changed labels, missing checkpoint files, invalid intervals, oversized offsets, partial append failure and a simulated write warning. |

Checks used R `identical()` on ordered integer memberships, exact interval endpoints and closure flags, score tables, recommendations and cluster counts. The upgrade comparison used direct one-worker 9081 results. Disk columns were read back before comparison. The 90 fresh comparisons included 14 zero-width ranges and eight runs with no eligible partitions. The test used controlled stops. It did not force a physical disk to fill or simulate power loss.

The test drivers used seeds 9082 and 819082, one thread per BLAS/OpenMP runtime, and separate processes for the two versions. The detailed tables are `cases.tsv` and `resume.tsv`. In `cases.tsv`, cap 0 means unrestricted.

## 中文摘要

Windows 版 MML 0.3.1.9082 在 45 张合成图上分别用磁盘和内存汇总结果，90 次结果全部与单线程直接计算一致。每次逐项核对按原顺序排列的细胞归属、精确区间及端点开闭、评分、推荐和群数。

另外 16 张图先由 9081 保存一至两个分片，再由独立的 9082 进程续跑。8 次将线程请求从 1 调至 2，8 次从 2 调至 1。全部 139 个计划分片完成，原有 24 个分片、头文件和输入的校验值保持不变。16 次结果均与 9081 直接计算完全一致。

四套回归测试均通过，覆盖文件截断、标签损坏、断点缺件、区间异常、超大偏移、追加中途失败和模拟写入警告。本次使用受控暂停，未实际写满磁盘或模拟断电。测试结果限于上述小图、Simple 引擎与文件完整性场景。

## Build identifiers

- Windows ZIP SHA-256 `3af17022fb1d9e81e7d23ca8a3dd210e26ac33f2737c9c59456c170953ad1ece`
- 9082 DLL SHA-256 `7d7a21e9de44dee5926b936765b0799cd8203721fc660d240b2a17778e4e5e19`
- 9081 DLL SHA-256 `b708eb03b43610062faaa343de9fcc62844806a8a5bc91201865fd27fb6efd30`

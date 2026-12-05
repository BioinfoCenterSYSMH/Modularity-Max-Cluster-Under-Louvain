# Linux allocation settings for ten-worker MML 9077.1 runs

[中文](README.zh-CN.md) · [MML 9077.1 package](../9077.1/README.md)

On Özel checkpoint tile 17, an average of 9.76 of ten workers held a task, while stable CPU samples averaged 6.88 cores. The previous Linux launcher limited glibc to two allocation arenas. This comparison raises that limit to twelve so threads can allocate and free memory in separate arenas. The Windows and Linux MML packages, Louvain decisions and checkpoint format are unchanged.

## Matched tests on each machine

Each setting ran twice in the order 2, 12, 12, 2. Both arms used all 44,256 Özel cells, the same shared library, the same ten CPUs and the same exact resolution window. Full calls include reading and preparing the graph, enumeration, durable publication, reading the interval back and assembling output. Times below are the mean of each pair.

- **Local Linux, tile 17.** Mean full-call time was 60.79 s and 19.84 s with limits of 2 and 12 (3.06×). Mean CPU use during enumeration was 5.07 and 9.51 cores. The higher process peak RSS in each pair was 5.98 and 6.15 GiB.
- **Local Linux, tile 379.** Mean full-call time was 9.47 s and 5.88 s with limits of 2 and 12 (1.61×). Mean CPU use during enumeration was 5.32 and 7.04 cores. The higher process peak RSS in each pair was 4.74 and 4.64 GiB.
- **Production server, tile 17.** Mean full-call time was 46.25 s and 29.85 s with limits of 2 and 12 (1.55×). Mean CPU use during enumeration was 7.44 and 9.26 cores. The higher process peak RSS in each pair was 5.97 and 6.14 GiB.
- **Production server, tile 379.** Mean full-call time was 10.76 s and 9.06 s with limits of 2 and 12 (1.19×). Mean CPU use during enumeration was 5.73 and 6.39 cores. The higher process peak RSS in each pair was 4.80 and 4.69 GiB.

Tile 17 contains 79 partitions and 88 intervals. The independent high-resolution window [350, 350.02) contains six partitions and six intervals. The tests checked every cell assignment, exact endpoints and closure, classical modularity and recommendation. On local Linux, both settings also reproduced all four frozen 1,000-cell full-domain output tables at one and ten workers. A glibc diagnostic observed two and eleven actual arenas under the respective limits. These two windows do not establish a whole-domain runtime.

## Select the setting before starting R

This example targets glibc-based Linux environments previously restricted to two arenas. The arena count does not assign memory to individual workers. The job retains its total memory limit. A fresh process can resume from the same ledger. To use the comparison baseline, replace 12 by 2.

The production job resumed on the same ten physical cores with an arena limit of 12. SHA-256 checks confirmed that all 53 previously sealed tiles were unchanged. At the time of verification the job had sealed 2 more. [Checkpoint verification](validation/server/recovery.json)

```sh
sh run-glibc.sh 12 Rscript --vanilla your_mml_driver.R
```

[Local evidence](validation/local/summary.json) · [Server evidence](validation/server/summary.json) · [Prespecified design](benchmark/PLAN.md) · [glibc manual](https://sourceware.org/glibc/manual/latest/html_node/Memory-Allocation-Tunables.html)

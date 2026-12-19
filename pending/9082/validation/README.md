# MML stress tests on 20,000 cells

**English** · [简体中文](README.zh-CN.md) · [Install the preview](../README.md)

We used a fixed NormalFibro graph with 20,000 cells and 773,743 undirected edges. Its SHA-256 is `bd3fd509e98ff624f57fe2d21bb7f919fc6bae4024765c691e58920e6e904ca8`. All timing runs on this graph use Simple Louvain, strict Jaccard weights with k = 20, all cluster counts and one BLAS/OpenMP thread. The process budget includes R objects already in memory. The container limit also covers other charges including filesystem cache. Call times exclude subsequent verification.

## Linux server

**Short range [0,1].** The two versions ran once each on the same eight physical cores with the same priority and a 3 GiB hard container limit. We ran 9082 first, then 9081. MML 9082 selected RAM and took 45.752 s. Version 9081 used 177 disk tiles and took 122.330 s. The newer call took 62.6% less wall time. Peak RSS fell from 894.44 to 778.61 MiB and CPU time from 657.728 to 328.161 s. Both matched the independent 9080 archive. [Checks](linux-short.json) · [Timings](linux-short.tsv)

**Full range [0,∞).** Both runs used the same eight physical cores, 12 GiB container limit, 4 GiB R process budget and unrestricted cluster counts. The two observations came from different time periods and scheduling conditions.

| Version | Call (s) | Process peak (MiB) | Container peak (GiB) | Planned → completed tiles | Retries | Retry time (s) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 9081 | 4078.425 | 1317.44 | 7.577 | 79 → 91 | 12 | 1043.112 |
| 9082 | 3448.490 | 1170.53 | 7.100 | 79 → 79 | 0 | 0.000 |

The full call took 15.4% less time and peak RSS fell by 11.2%. Version 9081 spent 1,043.112 s on unsuccessful scans. Version 9082 avoided these retries and saved 629.935 s overall. Its process used 7.80 cores on average. The 9082 run took 3,598.54 s including readback and independent checks. Container peaks cover the entire validation run.

Both versions returned 84,509 partitions over 84,811 intervals including eight isolated points. For all 1,690,180,000 cell labels, all 661 SHA-256 digests matched both 9081 and 9013. Each batch held 128 columns in the original cell order, except the last partial batch. We also checked cell order, exact endpoints and ownership, scores, recommendation and 24 independent resolutions. The binary table occupied 6.296 GiB. Both containers reported zero memory limit failures.

[Full-run resource use](linux-full.json) · [9013 comparison](linux-full-compare.json) · [9081 comparison](linux-prior.json) · [Tile timings](linux-tiles.tsv)

## What changed in the planner

1. **Short requests.** R 9081 budgeted for 100,000 partitions for any range on this graph. For [0,1] both new planners start with 1,100. The observed count was 468. MML still counts retained columns and can retry on disk.
2. **Full searches.** R estimates a scale s from the median of eligible edge thresholds sampled at up to 4,096 ranks. Where there are at least 32 eligible samples, automatic Simple disk scheduling spaces work uniformly in x = r/(s+r), up to the smaller of the requested bound and the all-singleton threshold. A remaining tail has its own tile. For s > 0 this mapping is strictly increasing. The exact inverse r = sx/(1−x) preserves the order of all cuts. The left child excludes a shared cut, the right child includes it and inherits the parent's upper endpoint. A closed last point can be processed alone. The sampled values set task locations only.
3. **Independent pairs.** An isolated pair with edge weight w splits at T/w, where T is the original total weighted degree. Simple keeps the nodes separate at equality. Equal weights split together. With p distinct positive pair weights the complete path has p + 1 partitions. R can split by rank among those exact events and release the allowance for a general move workspace.
4. **Resource and file checks.** Replanning credits part of the graph already in resident memory. Memory limits, current availability and the R vector heap still constrain each disk task. R checks the last byte of a column before seeking, verifies writes, rejects truncated data, and checks saved tiles before resuming. In Python, worker count can rise after a successful tile. Very long rational endpoints are preserved without changing the interpreter-wide integer conversion setting.

With **79 proposed tiles in both schedules**, we counted distinct partitions intersecting each tile using exact endpoints from the 9013 archive. The largest tile fell from 10,533 partitions to 1,418. The coefficient of variation fell from 1.454 to 0.301. This [fixed-count calculation](same-count.json) measures output balance. Time also depends on the work needed to find each partition.

## Additional Windows checks

The same four logical CPUs ran R 9081, 9082, 9082 and 9081 in that order, each in a new process with a 2 GiB process budget. The [four calls on the unit interval](short.tsv) took 152.67, 86.42, 78.07 and 143.91 s. Mean time fell from 148.29 to 82.25 s and mean process peak from 618.56 to 543.00 MiB. The old automatic plan used 316 disk tiles in both runs. The new plan used memory twice. Other work ran on separate logical CPUs. A changing allowance caused one 13.64 s retry in the separate disk test. The search completed with five tiles. At a 1,536 MiB software budget, MML used three workers and 23 disk tiles. All seven runs matched R 9080 for all 9,360,000 labels, 513 intervals including endpoint ownership, exact scores and recommendation. [R and Python comparisons](cross-language.json)

A second NormalFibro graph had 20,000 cells and 782,223 edges. Windows imposed [per-process commit limits](windows-job.json) via Job Objects. R received no explicit software budget. At 2 GiB, 9082 selected four workers and RAM, taking 48.30 s with a 534.22 MiB working-set peak. At 1.5 GiB it selected three workers and 29 disk tiles, taking 69.08 s with a 499.78 MiB peak. Both matched the forced-memory 9081 reference (43.57 s, 555.19 MiB) on all 346 partitions and 381 intervals. At 896 MiB, 9082 declined the search before writing data. Each condition ran once. The refusal is a conservative forecast.

The Windows full-range backup, launched before server access returned, used eight workers and a 4 GiB software budget. The call took 2,239.28 s with a 917.61 MiB process peak. All 79 tiles completed on the first attempt. [All outputs](full-compare.json) matched 9013. We report the machines separately.

## Failure modes and independent checks

- [Pair graph and file handling](final-receipt.json). The synthetic graph has 10,000 isolated pairs with weights 1 through 10,000. At 448 MiB, 9081 had stopped late. R 9082 returned all 10,001 partitions in 1.54 s with a 301.20 MiB peak. At 512 MiB it took 1.47 s with a 307.40 MiB peak. A misleading low memory record triggered a guarded restart on disk. Each run matched the formula for all 200,020,000 assignments, exact scores, interval endpoints and recommendations. Three insufficient-resource cases stopped safely. In four pressure tests each writer removed its own unfinished files and preserved the neighbouring file. Abrupt power loss and a physically full disk were outside these tests.
- [Checkpoint recovery](PUBLIC.md). We verified 90 random graph cases and 16 upgrades from 9081, including changes in worker count. All 24 previously saved tiles were preserved. The R package passed [19 test scripts](R-check.txt).
- [Seurat](seurat.tsv). Algorithms 1, 2 and 4 matched 9080 on 132 runs, including 30 point intervals and 1,296 queries. The comparison includes raw optimizer output and query labels. Run [the script](check-seurat.R) in a fresh folder with 9080 and its library path, then 9082 and its path. Another [30 range checks](extremes.tsv) covered zero, infinity, 1e−5000, 1e5000 and rational limits using [the installed R package](extremes.R).
- [Python](../python/validation/README.md). The Windows wheel passed [21 test groups](Python-tests.txt). The 2 GiB additional allowance selected RAM for [0,1] on the first run, taking 71.813 s. A 1 GiB allowance selected four tiles with one to four workers and took 165.328 s. Sampled additional memory was higher for this disk run (499.51 versus 438.29 MiB). All [468 exact scores](verified_scores.json) were independently recomputed. Python tests include simulated pressure and the isolated point 45/17 with neighbours 10⁻¹⁰⁰ away. Python Linux hard limits remain untested.

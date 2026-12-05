# MML 0.3.1.9077 shares deep branches with idle workers

[中文](README.zh-CN.md)

Near the end of an Özel run with ten workers, one 9062 worker still had work. Between 22:08:04 and 22:08:06 Beijing time it found a deep fork with two children while nine workers waited. This research build derives from frozen 9062 and lets idle workers take ownership of exact subintervals in new runs. The 9062 package and the live process remain intact.

## Local Özel tests

The Windows test used all 44,256 cells and 8,205,540 undirected edges. Adjacent production samples identified a closed interval near 530.36556–530.58905. They identify the window but do not store the full parent state. A separate unmodified 9062 serial run returned 17 partitions in 17 segments. Each paired run used one initial task and matched the reference memberships, interval bounds and endpoint ownership, exact modularity scores and recommendations.

- **Default threshold, four workers.** Mean full-call wall time was 8.90 s with transfers disabled and 9.50 s with transfers enabled. Mean process CPU use was 3.22 and 3.02 cores. Mean peak working set was 2.89 and 3.05 GiB.
- **Forced prefix continuation, four workers.** Mean full-call wall time was 43.69 s with transfers disabled and 11.56 s with transfers enabled. Mean process CPU use was 0.96 and 2.74 cores. Mean peak working set was 1.48 and 2.90 GiB.
- **Forced prefix continuation, ten workers.** Mean full-call wall time was 44.34 s with transfers disabled and 9.82 s with transfers enabled. Mean process CPU use was 0.96 and 4.19 cores. Mean peak working set was 1.48 and 4.64 GiB.

In the stress test, a separate library set the pending-queue threshold to zero for both conditions. Runs alternated off, on, on, off. With default thresholds, entering this narrow window directly already allowed the old scheduler to distribute work. CPU use is process CPU seconds divided by full-call wall time. Whole-domain speedup and the remaining production runtime are unknown.

## Interval ownership and use

The 9062 decision first determines the exact pieces, endpoints and ties. The recipient takes a whole piece and the state after the current move. The donor skips that piece only after the queue accepts it. A rejected offer restores the same state. After transferring a left prefix, the parent proceeds over its exact complement. The group barrier waits for all outstanding owners before sorting and merging results. Each transfer advances an actual node decision.

The multithreaded Simple engine enables this by default. Use `Sys.setenv(MML_PREFIX_DONATION="0")` to disable it and `Sys.unsetenv("MML_PREFIX_DONATION")` to restore it. Native output records accepted prefix jobs by recipient in `search_plan$scheduler$prefix_jobs_received`. Processes already running 9062 keep their loaded code. This build derives from 9062 independently of the 9074 checkpoint and 9076 progress prototypes.

[Per-run evidence](validation/) · [R source archive](downloads/MML_0.3.1.9077.tar.gz)

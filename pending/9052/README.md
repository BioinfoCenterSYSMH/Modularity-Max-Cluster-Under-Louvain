# MML 0.3.1.9052 engineering candidate

**English** · [简体中文](README.zh-CN.md)

The [R package source](MML/) includes the native Simple enumerator, its monitoring script and its regression tests. To try this version, install it in a separate R library from your regular MML installation. A C++17 toolchain is required for source installs. The branch retains the earlier R and Python implementations.

```r
remotes::install_github(
  "BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain",
  ref = "pending/mml-9048", subdir = "pending/9052/MML", upgrade = "never"
)
stopifnot(as.character(utils::packageVersion("MML")) == "0.3.1.9052")
```

### What changed

When Simple can prove that eight consecutive cells will each stay in their current group throughout a resolution interval, it can skip their individual checks. Version 9052 also records this evidence for cells identified by the fast stay check. For direct native input with self-loops, single-thread and parallel scores again agree with the 9048 scoring convention. The Özel input has no self-loops.

### Validation

On the 1,000-cell reference graph, one and ten workers each recovered 2,796 partitions and 2,882 resolution intervals. Memberships, exact boundaries, classical modularity and the recommendation matched the frozen reference. The source package passed R CMD check on Windows with R 4.6.0.

On the 44,256-cell Özel graph, processing the same 192 branch endpoints after the first took 42.75 seconds on one core, compared with 46.66 seconds for the earlier 9048 baseline. Each of the 193 endpoints matched for all 42,810 cells in the largest component. The complete ten-core run over [0, 0.5] took 23.16 seconds versus 23.30 seconds. Each returned the same 55 partitions and 57 intervals. These measurements cover the stated workloads. Full-domain runtime remains to be measured.

# MML 0.3.1.9064 research candidate

**English** · [简体中文](README.zh-CN.md)

This opt-in experiment extends the Simple engine from the stable engineering baseline 0.3.1.9062. Set `Sys.setenv(MML_CERT_BLOCKS="1")` before an enumeration. `Sys.unsetenv("MML_CERT_BLOCKS")` restores the default. The candidate keeps the full membership, interval, score and recommendation tables.

At the left end of a search interval, positive residual edges define proposed blocks. For every local move a bound accounts for all external communities. A block's local winner may have a negative score as long as it wins strictly against this bound. Equality with the bound is accepted only for a winning source community. Original degrees, total weight, visitation order and the ordering of candidates survive contraction. Certified partial paths are combined at an ordered union of exact resolution events, including the value at each event. This implementation tries blocks of at most 64 cells. A size, work or proof limit returns that native component and interval to the baseline search.

The 1,000-cell reference yielded 2,796 partitions over 2,882 segments with one and ten workers. A separate set of 726 small comparisons included negative-score winners, point intervals, a genuine failure of naive separation, and multiworker searches. All four tables matched for six full-graph Özel windows. In the window [100000,128000], five partitions matched and two single-worker trials per version averaged 1.405 and 0.945 seconds for baseline and candidate. The window [50000,50500] took longer with the experiment enabled. Full-domain tenfold acceleration remains an open research goal. The new certificate is supported by a mathematical argument and differential tests. It has no new Lean verification.

### Installation

```r
remotes::install_github("BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain",
  ref = "pending/mml-9048", subdir = "pending/9064/MML", upgrade = "never")
stopifnot(as.character(utils::packageVersion("MML")) == "0.3.1.9064")
```

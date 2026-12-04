# MML 0.3.1.9068 independent controls

**English** · [简体中文](README.zh-CN.md)

This independent research build exposes separate controls for the [9066 experimental algorithm](../9066/README.md). Engineering baseline 9062 and the default Simple search remain unchanged. No additional speedup is attributed to these controls.

```r
Sys.setenv(MML_CERT_BLOCKS="1", MML_CERT_EXTERNAL_BOUND="1", MML_CERT_CONFLICT_MERGE="1")
# Use your normal Simple-engine call here.
Sys.unsetenv(c("MML_CERT_BLOCKS","MML_CERT_EXTERNAL_BOUND","MML_CERT_CONFLICT_MERGE"))
```

- With the master switch off (default), the original 9062 search runs and ignores both child controls.
- With it on, both child switches default to 1. The external-bound switch enables the more precise comparisons to individual external vertices. The conflict-merge switch allows retrying after joining two uncertain blocks.
- With both children off, only the first conservative certificate is tried. With merging on and the sharper bound off, the method may merge a neighboring block conservatively. With the sharper bound on and merging off, an inconclusive test falls back directly.

All settings matched the four baseline tables in tests with negative winners, actual cross-block moves and five closed single-point partitions inside search intervals. One and ten workers reproduced the frozen 1,000-cell full path. With both controls on, the full Özel interval [50000,128000] reproduced all 64 partitions and 64 segments from 9066. [Proofs and full-output benchmark](../9066/README.md) · [Independent reference checks](../9066/independent-verification.md).

### Installation

```r
remotes::install_github("BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain",
  ref = "pending/mml-9048", subdir = "pending/9068/MML", upgrade = "never")
stopifnot(as.character(utils::packageVersion("MML")) == "0.3.1.9068")
```

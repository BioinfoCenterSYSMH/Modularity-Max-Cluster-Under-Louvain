# MML 0.3.1.9066 research candidate

**English** · [简体中文](README.zh-CN.md)

MML 9066 extends the [first certified-block prototype](../9064/README.md). With `Sys.setenv(MML_CERT_BLOCKS="1")`, the Simple engine can join the two proposed blocks implicated in a failed local comparison and certify them again. The default is off. To restore it, run `Sys.unsetenv("MML_CERT_BLOCKS")`. Engineering baseline 9062 remains available. The method keeps the full output contract.

For a moving unit U, sum the original residual contributions to each adjacent external vertex v. Across proposed blocks every individual residual is nonpositive. A legal external community contains an adjacent v, and its score is at most the contribution to this v. A local winner strictly above all those bounds therefore wins globally. At equality a winning source community takes precedence. The argument applies also to negative winning scores. An inconclusive comparison links two blocks for a fresh attempt. Every bound uses the global total weight and degrees, including after contraction. The implementation limits a block to 64 original cells and allows 24 conflict merges; the original search handles larger or uncertified cases.

One and ten workers reproduced all 2,796 partitions and 2,882 segments of the frozen 1,000-cell reference. All 726 targeted comparisons matched. The nine-cell counterexample required one conflict merge. On the 44,256-cell Özel graph, the full membership, intervals, scores and recommendations agreed throughout a high-resolution window [50000,128000]. Two conflict merges certified 41 nontrivial blocks containing 180 cells. The 64 partitions and 64 segments matched exactly. Four alternating single-worker trials took 1.91, 1.00, 1.00 and 1.88 seconds (9062, 9066, 9066, 9062). This is a **1.90-fold speedup for this window**, including preparation, enumeration and full native return. Large residual components still trigger fallback in the measured low and middle ranges. Whole-domain speedup remains unmeasured. The new certificate has a mathematical proof and differential tests; the existing Lean project covers earlier results.

### Installation

```r
remotes::install_github("BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain",
  ref = "pending/mml-9048", subdir = "pending/9066/MML", upgrade = "never")
stopifnot(as.character(utils::packageVersion("MML")) == "0.3.1.9066")
```

[Proof for the original certificate](research/certificate-9064.en.md) · [Proof for conflict merging](research/certificate-9066.en.md) · [Optional post-processing for lossless membership compression](research/compact.R)

[Additional validation](independent-verification.md)

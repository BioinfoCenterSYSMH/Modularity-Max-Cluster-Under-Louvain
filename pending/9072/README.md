# MML 0.3.1.9072 differential execution experiment

MML 9062 remains the production baseline. MML 9070 remains the continuous-certificate research reference. This opt-in prototype runs on the 9062 native Simple path and preserves complete membership output. No public release or default change is proposed. The five finite windows below provide no evidence of an order-of-magnitude gain over the full resolution axis.

## A common move updates both children

Two adjacent child intervals can differ at just one cell. The second child is then represented by the first child's state plus that one membership difference. The exact pivot weight supplies any missing or vanished candidate. Common moves update one membership state and notify neighbors once. On disagreement the second state is materialized and the usual 9062 logic continues.

```r
# In a fresh R process
Sys.setenv(MML_DIFFERENTIAL = "1")
library(MML)
```

## Wall time with identical complete output

| Resolution window | 9062 s | 9072 s | 9062/9072 | Partitions / segments | Peak working set GiB, old / new |
|---|---|---|---|---|---|
| 0 – 0.125 | 9.920 | 9.830 | 1.009 | 53 / 55 | 1.149 / 1.149 |
| 59.3066 – 59.3067 | 3.760 | 3.735 | 1.007 | 3 / 3 | 1.135 / 1.135 |
| 59.30 – 59.31 | 17.060 | 17.200 | 0.992 | 21 / 21 | 1.065 / 1.071 |
| 170.94 – 170.96 | 25.095 | 25.170 | 0.997 | 13 / 13 | 1.424 / 1.420 |
| 350 – 350.02 | 6.475 | 6.370 | 1.016 | 6 / 6 | 1.115 / 1.118 |

The full Özel graph has 44,256 cells and 8,205,540 undirected edges. Each finite window used four fresh single-worker processes in A/B/B/A order on the same Windows logical CPU. Times are means of two; peak memory is the larger process peak. Calls start with the same in-memory input and end with the four complete native tables; input deserialization and result persistence are excluded. Tests use exact R object identity. These windows do not estimate full-domain elapsed time.

## Work in the native enumeration path

| Window | Core seconds off/on | Baseline core in paired region | Collections off/on | Cold adjacency entries off/on | Pivot entries read | Shared moves | Block-skipped visits |
|---|---|---|---|---|---|---|---|
| 0 – 0.125 | 9.154 / 9.104 | 17.8% | 950,799 / 948,728 | 309,093,317 / 307,861,705 | 32,037 | 66,560 | 967,188 |
| 59.3066 – 59.3067 | 3.149 / 3.187 | 22.8% | 248,553 / 248,481 | 115,951,163 / 115,637,572 | 1,696 | 58 | 341 |
| 59.30 – 59.31 | 16.372 / 16.395 | 14.5% | 1,356,816 / 1,352,080 | 635,108,931 / 630,989,445 | 14,414 | 15,543 | 2,867 |
| 170.94 – 170.96 | 24.789 / 24.476 | 8.3% | 939,478 / 938,727 | 378,413,083 / 377,877,118 | 4,094 | 24,266 | 28 |
| 350 – 350.02 | 5.801 / 5.833 | 20.3% | 225,413 / 225,455 | 76,477,504 / 76,472,241 | 996 | 1,682 | 442 |

Separate diagnostic builds measured plan.scan and the paired execution region, and counted work without changing the enumerator's decisions. Off/on refer to the switch in the same diagnostic build. Cold reads cover candidate collection; neighbor notifications form a separate category. Instrumented timings are kept separate from production wall time.

## Feasibility on pairs of actual trajectories

| Two fixed resolutions | Post-fork visits | Peak differing nodes | Same source and winner | Global bound | Local bound | Cost-weighted local bound | Identical run median/max |
|---|---|---|---|---|---|---|---|
| 0.05 / 0.06 | 1,400,058 | 57 | 99.98% | 99.96% | 99.96% | 99.73% – 99.73% | 490 / 549,851 |
| 59.3066 / 59.3067 | 1,407,495 | 111 | 99.79% | 64.25% | 98.31% | 97.99% – 97.99% | 271 / 9,000 |
| 170.94 / 170.96 | 636,739 | 197 | 99.63% | 17.15% | 89.19% | 89.44% – 89.44% | 162 / 27,903 |
| 350 / 350.02 | 722,637 | 101 | 99.83% | 18.91% | 95.06% | 96.79% – 96.79% | 301 / 29,563 |

These comparisons synchronized the two fixed-resolution runs on the 42,810-node largest component, retaining the original graph total. Weights are observed native 9062 target-path thread cycles after the first split on the shared root-level scanning horizon, with timer overhead deducted. Coverage describes potential certificates on those states. Actual window enumeration has caches, shared prefixes and distinct reachability constraints. The low pair reconverged later. No aligned 1024-row block at the main pair satisfied the local bound throughout.

## What sixteen branches can share

Sixteen different output intervals were probed at exact interior points for the first two root sweeps. Grouping equal source/winner pairs with hindsight gives 15.91 times fewer action evaluations versus sixteen independent streams, and 5.61 times fewer versus a tree already sharing identical prefixes. Those are action-count bounds for the sample. The next structural question concerns dependency sharing across many separated subtrees, including state notifications and later levels.

## Verification

The full nonnegative 1,000-cell path matched the historical four tables at one and ten workers, with 2,796 partitions and 2,882 segments. All 5,722 native calls on 1,023 five-node graphs and 13 special cases matched the frozen outputs, including the isolated closed point 24/11. An independent check build re-solved 115,737 shared action pairs and checked reconstructed states in two real windows. The primary pair also matched the agreement masks from 1,412,730 independent ordered visit pairs. See the [algebraic proof](PROOF.md). No new Lean theorem is claimed.

### Installation

```r
remotes::install_github("BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain",
  ref = "pending/mml-9048", subdir = "pending/9072/MML", upgrade = "never")
stopifnot(as.character(utils::packageVersion("MML")) == "0.3.1.9072")
```

Run `python mathcheck.py` in this directory to reproduce the independent small-state rational checks. It writes aggregate counts to `qa/math.json`.

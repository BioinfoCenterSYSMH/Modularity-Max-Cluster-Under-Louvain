# MML 0.3.1.9070 continuous decision certificates

**The research engine reproduced the exact outputs and remains slower than the stable 9062 engine.** It computes a rational interval for a decision, reuses certificates across distinct execution paths, and restores previously certified sequences of moves. The regular MML entry stays unchanged. The existing high-resolution graph decomposition from 9068 is preserved.

### What the prototype does

At a fixed state each candidate community has an affine score. The engine checks where the winning line remains admissible under the original tie order, then intersects that interval with the reachable history. For changed states it bounds all old competitors in up to four volume bins and upgrades to an upper envelope after repeated failures. New candidates are checked individually. A changed source, a missing incumbent or an insufficient bound triggers exact calculation. Affine endpoints use directed tie ownership and arbitrary-precision rational comparisons. A finite upper bound also allows competitors that lose throughout the interval to be excluded from intersection construction.

Verified read sets and exact net writes allow an entire block of visits to be transferred. A checkpoint can additionally restore the precise layer, scan position, labels, volumes and incoming changed flag of a reachable prefix. A contraction can be reused under the same parent and full ordered canonical partition. Auditing expands the skipped visit word for independent checking. Each worker currently owns its cache. The exact uncached variant produces the sharp next boundary; cheaper sufficient certificates can expire earlier. See the [mathematical argument](PROOF.md) and [measured results](RESULTS.json).

### Full Özel graph measurements

44,256 cells and 8,205,540 undirected edges, original k=30 weights. Each closed window was completed by one computational thread on the local Windows machine, with identical membership, segment endpoints and inclusion, exact modularity scores and recommendations. Independent R processes ran in A/B/B/A order. Timing includes native graph build and full output from an in-memory triangle. For the full graph the first 128 nodes per layer used rich certificates, with blocks of 32. Audit and ledger collection were disabled for timing. No fallback occurred.

| Resolution window | Partitions | 9062 mean seconds | 9070 mean seconds |
|---|---:|---:|---:|
| 0 to 0.000001 | 1 | 2.53 | 10.615 |
| 59.3066 to 59.3067 | 3 | 3.70 | 22.27 |
| 100000 to 100001 | 1 | 1.325 | 4.215 |

Three checkpoints in the middle window represented 1,791,296 visits. Of the row certificates, 135 served at least two distinct target paths, with a maximum of four. There were 21 block applications covering 672 decisions. No individual block certificate in this window was reused on two distinct target paths. On the 80-cell induced graph, a row certificate served up to 113 distinct paths and a block certificate up to 14. Paths were distinguished by the complete visit word and round/layer boundaries.

The first whole-graph prototype averaged 59.95 seconds on the middle window. The finite-window filter avoided constructing 88,571,078 candidate intersections there and formed three in its direct-row channel. The final middle-window mean was 22.27 seconds; the two prototype means come from separate paired batches. Candidate collection and winner selection still consumed about 18.69 seconds, certificate construction and bounds 1.42 seconds, contraction 0.81 seconds and scoring 0.16 seconds. Successful checks, failed checks, upgrades, transfers, explicit updates, build, output and residual time are reported separately.

### Accuracy, weighting and scope

* The independent 9062 trace build records all node choices, sweep and layer ends and the exact next failure of the right-limit path. The full-graph windows reached five, three and two levels. They contributed 18,751,913 observed reference decisions across probes, including repeated prefixes. We verified chart interiors against the next exact failure and tested closed endpoints independently.
* Decisions served by certificates accounted for 53.53% of instrumented 9062 **fixed-trajectory decision thread cycles** in the middle window. Timing overhead was calibrated; this fraction measures gross covered reference work and excludes candidate validation costs. Low and high windows had about 0.14% and 0.009% coverage. Paired complete calls are the speed comparison.
* On the frozen 1,000-cell NormalFibro graph the new entry completed the entire nonnegative axis with one and four threads, without fallback. The 519 scheduled pieces contained full continuous enumerations. Both runs exactly matched the stable four tables with 2,796 partitions and 2,882 segments. Forced budget fallback was tested independently. The ordinary package entry retained the one- and ten-worker regressions.
* Three configurations covered all 1,023 nonempty unweighted five-vertex graphs. Additional checks covered empty and diagonal inputs, a point-only partition at 24/11, 220-bit endpoint perturbations and wide integer weights. Across three graphs the sharp mode reproduced 484 exact right-hand trajectory boundaries with their finite endpoint tie ownership. Windows R CMD check passed with manual and vignette builds disabled; the binary was independently reinstalled. The retained 9068 path reproduced all 64 partitions and segments in the frozen full-graph window [50000,128000].

The first 34 minutes of an earlier 9062 full-domain observation attributed 82.05% of CPU time to post-fork scanning. Holding the remaining cost constant gives an idealized ceiling of 5.57 times for eliminating that stage. Achieving ten times under the same distribution also requires eliminating at least 7.95 percentage points elsewhere. That historical window does not determine full-domain runtime. No full-domain Özel speedup has been established. The implementation is supported by a mathematical argument and differential tests; the new code has no separate Lean proof.

### Running the research entry

```r
z <- MML::MMLContinuousResearch(input, lower="0", upper="Inf",
                                control=list(chunk=12L))
z$path
z$fallback
```

Pass the prepared MML triangle fields n, i, j, type (or types), values, overlap and k, with one-based edge and type indices. Set rows, blocks, checkpoint, coarse or band to zero to disable individual methods. enabled=0 selects the stable solver. rich_nodes limits rows offered detailed certificates. cuts and workers configure interval scheduling. A budget failure on any shard discards the experimental answer and recomputes the entire window with the stable scanner. These work counters do not impose a hard memory limit. Continue using 9062 for production work.

### Installation

```r
remotes::install_github("BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain",
  ref = "pending/mml-9048", subdir = "pending/9070/MML", upgrade = "never")
stopifnot(as.character(utils::packageVersion("MML")) == "0.3.1.9070")
```

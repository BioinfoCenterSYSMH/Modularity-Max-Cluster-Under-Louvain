# MML update candidates

**English** · [简体中文](README.zh-CN.md)

## MML plans for the search range · R 0.3.1.9082 and Python 0.3.1b15

MML uses the requested resolution range to estimate result size. This preview improves disk scheduling and checks for incomplete files. [Downloads and 20,000-cell stress tests](9082/README.md)

## MML adjusts to available memory · R 0.3.1.9081 and Python 0.3.1b14

Preview memory demand, set a worker ceiling and read large membership tables from disk. The tests compare individual cell labels, exact intervals, scores and recommendations under different memory budgets. [Downloads, usage and results](9081/README.md)

## Faster Seurat Louvain paths · MML 0.3.1.9080 for R

Resume at the first decision that can change, keep the seeded visit order and evaluate exact ties. On the 406-cell graph the full two-worker comparison took 176.68 seconds in 9079 and 85.64 seconds in 9080, with identical outputs. [Downloads, polynomial bound, correctness and timings](9080/README.md)

## Seurat Louvain with a final cluster limit · MML 0.3.1.9079 for R

Search all nonnegative resolutions with a cap on the number of clusters after singleton reassignment. The optional final-only mode can skip entire intervals with a proven lower bound. [Downloads, proof and timings](9079/README.md)

## Seurat Louvain candidate · MML 0.3.1.9078 for R

This candidate accelerates both Seurat Louvain algorithms by reusing decisions across certified resolution intervals. The comparison with 9077.1 includes exact memberships, interval boundaries, elapsed time and memory. [Installation, results and downloads](9078/README.md)

## Latest beta · MML 0.3.1.9077.1 for R

[Windows binary for R 4.6 (.zip)](https://raw.githubusercontent.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/c6306e2e252646c1c84a06c15699351dbc1cf444/pending/9077.1/downloads/MML_0.3.1.9077.1.zip) · [R source package (.tar.gz)](https://raw.githubusercontent.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/c6306e2e252646c1c84a06c15699351dbc1cf444/pending/9077.1/downloads/MML_0.3.1.9077.1.tar.gz) · [Checkpoint and resume guide](9077.1/README.md) · [Linux thread settings](9077.1-glibc/README.md)

With Simple Louvain, you can save completed resolution intervals, resume an interrupted run and change the worker count when you resume.

### Earlier versions and project documentation

**[Engineering candidate MML 0.3.1.9074](9074/README.md)**

**[Engineering candidate MML 0.3.1.9072](9072/README.md)**

**[Engineering candidate MML 0.3.1.9070](9070/README.md)**

**[Engineering candidate MML 0.3.1.9068](9068/README.md)**

**[Engineering candidate MML 0.3.1.9066](9066/README.md)**

**[Engineering candidate MML 0.3.1.9064](9064/README.md)**

**[Engineering candidate MML 0.3.1.9062](9062/README.md)**

**[Engineering candidate MML 0.3.1.9060](9060/README.md)**

**[MML 0.3.1.9058 engineering update](9058/README.md)** · Source, installation and timing against 9052 on Özel.

**[Latest engineering candidate: MML 0.3.1.9052](9052/README.md)** · Source, installation and validation on Özel.

This branch stages four source trees for review. For a new R analysis, start with [MML 0.3.1.9047](MML/). The code at the repository root, the Lean proofs, and the existing releases remain available.

| Source | Intended use |
| --- | --- |
| [MML 0.3.1.9047](MML/) | Regular R package for Seurat. In the Simple engine, a cell's neighbors occupy consecutive entries and edges share exact weights. |
| [MML 0.3.1.9048](MML-engineering/) | R engineering build with the same compact adjacency change and additional counters for timing and memory studies. |
| [Python compact](python-compact/) | Simple Louvain from Python, derived from the 9044 native interface. Includes the compact adjacency implementation and a ten-cell example. |
| [Python progress prototype](python-progress/) | Separate 9044-based Simple implementation. Reports completed initial resolution intervals and local branch activity during enumeration. |

From a checkout of this branch, install the regular package with `R CMD INSTALL pending/MML`. The engineering build has the same R package name. Use a separate R library if you want to keep both installed. Each Python directory contains source build instructions and an example.

### What was verified

- The regular and engineering R candidates passed `R CMD check`. With one and sixteen native workers, each reproduced the complete 1,000-cell reference with 2,796 distinct partitions and 2,882 intervals. Ordered cell memberships, exact interval bounds and endpoint inclusion, modularity scores and recommendation matched.
- Fresh installs from the staged R sources also reproduced all 12 partitions and 12 intervals of the ten-cell example, and all 975 partitions and 992 intervals of the 498-cell HESC example.
- On the 44,256-cell Özel graph, a complete 16-worker scan over `[0, 0.5]` took 45.93 seconds with 9044 and 22.32 seconds with 9048 on average over two runs each. All four output tables matched. In a separate single-worker comparison, after the first leaf the same 192 subsequent leaves took 49.065 and 49.059 seconds. The largest measured savings came from preparation. These measurements cover specific workloads.
- The compact Python build also reproduced the 1,000-cell reference and two complete Özel windows. The progress prototype separately reproduced the 1,000-cell reference with four workers. Its interval counter measures completed intervals. Wall time per interval varies.

R source archive SHA-256 values used for the validation above are listed below for provenance. This branch contains editable source, with package-build metadata omitted.

- 9047: `c47238ddb2492fca54dff27c47e2a2b20c8b80af82e754b03a9f38ca269f8703`
- 9048: `fcda6fb3b936fb109aef0a9a391f0541431f95ed55db5ec6e431ddc01ba5b598`

The R package READMEs retain the historical 9014 notes, and the engineering monitor README retains the 9016 notes. Each package’s DESCRIPTION identifies the current version. This guide covers the update candidates.

- [0.3.1.9075 · Experimental terminal cut certificate](9075/README.md)

- [0.3.1.9076 · Exact search coverage and empirical ETA](9076/README.md)

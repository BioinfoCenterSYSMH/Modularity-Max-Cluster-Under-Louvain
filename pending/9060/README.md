# MML 0.3.1.9060 engineering experiment

**English** · [简体中文](README.zh-CN.md)

The Simple engine can mark a cell that is alone in its original group if its best possible score for joining another group is at most zero throughout the resolution interval. The cell stays in place even at a tie. Version 9058 checked this condition one cell at a time. This version skips consecutive certified cells in their original visit order. A move into a marked cell’s group immediately clears its mark. Contracted levels, diagonal inputs and arbitrary-precision node visits follow the existing implementation.

On the 1,000-cell reference graph, 1, 2, 4, 10 and 16 workers reproduced all 2,796 partitions and 2,882 intervals. The four reference tables matched exactly. Additional checks covered the ten-cell and HESC examples, exact boundary points, diagonal inputs, tied recommendations and bit positions at word boundaries. The source passed R CMD check on Windows with R 4.6.0.

On the 44,256-cell Özel graph, the Windows single-core interval [10000, 10000.02] required 11,522 node visits, down from 216,273. Mean call time changed from 1.410 to 1.375 seconds. At [350, 350.02] the mean was 6.625 seconds for each version. Disabling the new mechanism restored the baseline visit count in both windows. In a separate held-out interval [1000, 1000.25], all ten partitions, all ten intervals and five individually queried boundary points matched 9058. The same output format and resolution coverage were used throughout.
### Linux results on Özel

Twenty complete comparisons across five workloads reproduced their frozen references. On one core, processing the 192 endpoints after the first took an average of 35.06 seconds with 9058 and 36.65 seconds with 9060. On ten cores, the complete [0, 0.5] interval took 21.04 and 20.62 seconds. In [350, 350.02] the means were 23.13 and 23.43 seconds. In [1000, 1000.25], combining the initial four runs with four in reverse order gave medians of 13.95 and 13.69 seconds. The prototype remains available for high-resolution experiments. We retained 9058 as the base for the following iteration. The 180-second full-domain observation confirmed active workers; whole-domain elapsed time has not been measured for this candidate.

### Installation

```r
remotes::install_github("BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain",
  ref = "pending/mml-9048", subdir = "pending/9060/MML", upgrade = "never")
stopifnot(as.character(utils::packageVersion("MML")) == "0.3.1.9060")
```

# MML adjusts the search to available memory

**English** · [简体中文](README.zh-CN.md) · R 0.3.1.9081 · Python 0.3.1b14 · Update candidates

A sparse input graph can produce a large table. Each of `P` distinct partitions assigns a label to each of `n` cells. One copy needs about `4 × n × P` bytes. Limiting the number of clusters in a partition still allows many distinct partitions.

MML estimates how much space the graph, workers and results will need. Keep `storage="auto"` and give MML a persistent output folder. It can then use memory for small results and fetch columns from disk when the table grows large. It keeps the requested resolution range and cluster cap.

## Install the candidate

| Environment | Package | Source |
| --- | --- | --- |
| Windows x64, R 4.6 | [R binary](downloads/MML_0.3.1.9081.zip) | [R source](downloads/MML_0.3.1.9081.tar.gz) |
| Windows x64, Python 3.10+ | [Wheel](downloads/mml_clustering-0.3.1b14-py3-none-win_amd64.whl) | [Python source](downloads/mml_clustering-0.3.1b14.tar.gz) |

Use the matching file from this directory. On Windows, install the R package with `install.packages("MML_0.3.1.9081.zip", repos=NULL, type="win.binary")` after installing the [R dependencies](MML/DESCRIPTION). For Python run `python -m pip install mml_clustering-0.3.1b14-py3-none-win_amd64.whl`. The candidate leaves existing releases unchanged. [SHA-256 checksums](SHA256.json)

## Use the R package

```r
library(MML)
obj <- VerifyLouvainExample("ten_cells")
plan <- MMLMemoryPlan(obj, workers = 4L)
plan[c("workers", "storage", "headroom_mb", "estimated_peak_mb")]
fit <- EnumerateLouvain(obj, graph = "RNA_snn", workers = 4L,
                        max_clusters = Inf, storage = "auto",
                        output_dir = "mml-results")
out <- MMLResults(fit)
out$settings$storage
MMLReadPartitions(out, "P1")
if (out$settings$storage == "disk") {
    print(out$settings$search_plan$allocation$tiles)
    saved <- readRDS(out$settings$index)
    print(MMLReadPartitions(saved, "P1"))
}
```

Replace `obj` with your Seurat object. The example requests every cluster count. The usual default is at most 101 clusters. Set `storage="disk"` to try disk reads on a small graph. The result stores absolute paths. Keep the binary files in place. With no `output_dir`, R uses a session temporary directory for disk output.

- **Set a budget.** R's `memory_limit_mb` covers the whole process including objects already loaded. It defaults to the visible environment limits. R checks its vector heap separately. For a changing allocation, supply a function that returns the current total budget in MiB. In disk mode each new tile gets a fresh check. `workers` is a ceiling.
- **Reuse timing data.** Pass `history` as a data frame of comparable runs on the same graph, settings, range and machine. Each row gives `storage`, `workers`, `elapsed` in seconds and `extra_mb`, the peak MiB above starting RSS. MML takes the fastest median among settings that fit its estimates and whose highest recorded memory increase fits the budget. For a new workload, it estimates the choice using graph size, worker costs and a column-count scenario. It reserves 20% of headroom in the plan.
- **Read large results.** Simple, Seurat Louvain 1/2 and Leiden 4 support disk membership in R. Use `MMLReadPartitions(out, raw=TRUE, partitions=1L)` for a retained raw optimizer column. Scores, queries and interval metadata remain in memory. Requesting every column loads a full table.
- **Resume Simple.** Set `checkpoint_dir` to a fresh persistent folder. Repeat the same call to reattach results to the object or use `MMLResume` to change worker count, budget and output storage. Completed checkpoint boundaries stay fixed. If a saved tile is too large, raise the budget or start a new directory with more parts. [Checkpoint interface](MML/man/MMLResume.Rd)

## Use the Python package

```python
from mml_clustering import load_example, enumerate_louvain, open_result

g, cells, k = load_example("ten_cells")
out = enumerate_louvain(g, k=k, cell_names=cells, workers=4,
                        max_clusters=float("inf"), output_dir="mml-results")
print(out.settings["memory_plan"])
if out.settings["storage"] == "disk":
    out = open_result(out.settings["disk_directory"])
print(out.partitions["P1"])
```

Python's `memory_limit_mb` specifies **additional** space for staging and computation. Simple supports memory-mapped disk output. Seurat Louvain and Leiden use RAM and can reduce worker count. Pass prior `settings["memory_plan"]` dictionaries in `history` for the same task. [Python usage and build instructions](python/README.md)

## How the search preserves the result

Simple uses sampled edge thresholds to place work. R also uses the relative workload pattern from a separate NormalFibro replicate. Python can use earlier tile times and column counts. These estimates only select cuts. If a free interval needs a smaller tile, a new cut `c` gives the left child all values below `c` and the right child the exact point `c` and values above it, within the parent. The right child inherits the original upper endpoint. Every point therefore has one owner, including an isolated solution at a cut. Native scans keep the original graph and scoring rules.

The disk merge follows resolution order. It verifies the full sequence of cell labels before reusing a partition ID. Adjacent segments of the same partition merge only when their union covers the join. This preserves gaps from a cluster cap. The exact classical scores and recommendation refer to the merged IDs.

## What the tests show

On 5,000 NormalFibro cells with four workers, a 900 MiB R budget led to 33 disk tiles. The Windows process peaked at 399.93 MiB versus 794.46 MiB in 9080. Enumeration took 278.42 s versus 247.39 s. All 18,147 partitions and 18,296 intervals matched. Each configuration ran once.

On a synthetic graph of 12,000 vertices, the Windows R package chose disk output under a 512 MiB software budget. The process peak fell from 540.43 to 330.70 MiB. Total time including startup and serialization rose from 4.22 to 5.14 seconds. All 72,012,000 labels agreed with 9080 and the independent formula. On smaller graphs, disk overhead can outweigh any savings. [Test conditions and results](validation/README.md)

A short-lived allocation, an abrupt change in system load or a large index can still exceed the estimate. A complete in-memory search may restart on disk. Very small tiles can spend considerable time repeating work. The fastest choice for a new graph remains an estimate.

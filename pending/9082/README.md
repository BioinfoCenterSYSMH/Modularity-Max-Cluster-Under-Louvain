# MML plans memory use for the requested resolution range

**English** · [简体中文](README.zh-CN.md) · R 0.3.1.9082 · Python 0.3.1b15 · Preview

**Start with `storage="auto"` and set a worker ceiling.** A short search can fit in memory even when a full search on the same graph would produce gigabytes of labels. The planner uses the graph, the resolution range and the available memory to choose a starting configuration. The search keeps the exact endpoints and cluster limit you requested.

On a Linux server with eight physical cores, the full 20,000-cell search with unrestricted cluster counts finished in **57.47 minutes**. The previous run took 67.97 minutes. All 79 tiles completed on the first attempt. The shorter search from 0 to 1 took 45.75 seconds under a 3 GiB container limit. Each build ran once per server condition.

[Measured performance and boundary tests](validation/README.md) · [Checksums](SHA256.json)

| Environment | Installable package | Source |
| --- | --- | --- |
| Windows x64, R 4.6 | [R binary](downloads/MML_0.3.1.9082.zip) | [R source](downloads/MML_0.3.1.9082.tar.gz) |
| Windows x64, Python 3.10+ | [Wheel](downloads/mml_clustering-0.3.1b15-py3-none-win_amd64.whl) | [Python source](downloads/mml_clustering-0.3.1b15.tar.gz) |

## R uses a budget for the whole process

Install the [R dependencies](MML/DESCRIPTION) and run `install.packages("MML_0.3.1.9082.zip", repos = NULL, type = "win.binary")` from your download folder. The example asks for every cluster count in the closed interval from 0 to 1. Replace the example object with a Seurat object that contains an SNN graph.

```r
library(MML)
obj <- VerifyLouvainExample("ten_cells")
plan <- MMLMemoryPlan(obj, workers = 4L, r_max = 1, memory_limit_mb = 2048)
plan[c("storage", "workers", "estimated_columns", "budget_mb")]
obj <- EnumerateLouvain(obj, workers = 4L, r_max = 1, max_clusters = Inf,
                         storage = "auto", memory_limit_mb = 2048,
                         output_dir = "mml-results")
out <- MMLResults(obj)
out$settings$storage
out$settings$memory_plan
MMLReadPartitions(out, partitions = 1L, memory_limit_mb = 2048)
```

- Set `r_max = Inf` for all nonnegative resolutions. The usual cluster cap is 101. The number of distinct partitions can be much larger than the number of clusters in any one partition.
- Use the same effective upper resolution in a separate preview. The call to `EnumerateLouvain` plans automatically. For a changing allocation, `memory_limit_mb` can be a function returning the current total in MiB. The native scan samples memory and each disk tile gets a fresh plan. The initial plan and actual storage appear separately. If the guarded in-memory search reaches its allowance, automatic mode can start again on disk.
- The [history option](MML/man/MMLMemoryPlan.Rd) uses comparable measurements on the same machine, graph and search. Include `r_max` to distinguish ranges. The planner compares median times and checks the largest measured memory increment for each configuration. A previous fast run still has to pass the current resource checks.
- R supports disk-backed partitions for Simple, Seurat Louvain 1 and 2, and Leiden 4. Keep the index and binary files in place. Without a persistent output directory, temporary output expires with the session. Scores, intervals and queries still use memory. Read a few columns at a time with [MMLReadPartitions](MML/man/MMLReadPartitions.Rd). Its optional read budget is separate from the enumeration budget.
- For a long **Simple** job, specify a persistent `checkpoint_dir` to save completed intervals. [Resume with a different worker count](MML/man/MMLResume.Rd). Saved interval boundaries remain fixed. A large checkpoint tile may require additional memory to finish.

## Python uses a budget for additional memory

Install with `python -m pip install ./mml_clustering-0.3.1b15-py3-none-win_amd64.whl`. The package uses a separate native process. Simple can write to disk and increase its worker count between tiles when measured headroom allows. Seurat Louvain and Leiden use RAM. [Python settings and examples](python/README.md)

```python
from mml_clustering import load_example, enumerate_louvain

g, cells, k = load_example("ten_cells")
out = enumerate_louvain(g, k=k, cell_names=cells, workers=4,
                        r_max="1", max_clusters=float("inf"),
                        memory_limit_mb=2048, storage="auto",
                        output_dir="mml-results")
print(out.settings["memory_plan"])
print(out.partitions["P1"])
```

## How the planner balances speed and memory

Each partition stores one integer label per cell. With `n` cells and `P` distinct partitions, one label table occupies about `4 × n × P` bytes. For a positive finite Simple range starting at zero, both planners use a starting estimate of `5 × min(n, ceil(√n) + ceil(r_max × mean degree))` on graphs with edges. A full range uses `5n`. The estimate affects scheduling only. The number of actual partitions can fall on either side of the estimate.

R distributes automatic Simple disk intervals more densely at low resolutions and more widely in the tail. On a graph made of isolated nodes and independent pairs, it can count the distinct weight classes directly. A disk split assigns the shared endpoint to one child. A closed final point can occupy its own tile. The optimizer evaluates the same graph and exact scores throughout.

These budgets guide the search. A sudden loss of available memory, short allocation spike, large index, full disk or hard process termination can interrupt a run. Disk output saves space for large tables and may add overhead for a small one. Speed depends on the workload and machine.

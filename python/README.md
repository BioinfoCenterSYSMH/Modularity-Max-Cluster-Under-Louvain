# MML for Python

**English** · [简体中文](README.zh-CN.md) · [MML overview](../README.md)

Which cells change groups as you vary the resolution? MML lists every clustering your chosen algorithm can produce on a fixed shared nearest neighbor (SNN) graph within your search limits.

## Install

Use Python 3.10 or later. On Windows x64 or Linux x86-64 (glibc 2.28+), run this in a terminal. The [package list](wheels.txt) selects the wheel for your system and checks its hash.

```sh
python -m pip install -r https://raw.githubusercontent.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/v0.3.1.9080/python/wheels.txt
```

The Python package `mml-clustering` has its own version, **0.3.1b13**. It runs independently of R. pip installs NumPy, SciPy and pandas.

<details>
<summary>Direct downloads and source installation</summary>

**Windows x64**

```sh
python -m pip install "https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/download/v0.3.1.9013-beta.13-mml/mml_clustering-0.3.1b13-py3-none-win_amd64.whl"
```

**Linux x86-64 with glibc 2.28 or later**

```sh
python -m pip install "https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/download/v0.3.1.9013-beta.13-mml/mml_clustering-0.3.1b13-py3-none-manylinux_2_28_x86_64.whl"
```

**Build from source** with a C++17 compiler and Boost 1.75+ headers including JSON and Multiprecision. If needed, set `CXX` to the compiler and `BOOST_INCLUDEDIR` to the directory containing `boost/`.

```sh
python -m pip install "https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/download/v0.3.1.9013-beta.13-mml/mml_clustering-0.3.1b13.tar.gz"
```

</details>

## Which cells change groups?

Run these examples in order. The package includes a SciPy sparse graph, the cell names and the neighbor count `k`.

```python
from mml_clustering import load_example, enumerate_louvain

snn, cells, k = load_example("ten_cells")
fit = enumerate_louvain(snn, cell_names=cells, k=k, max_clusters=float("inf"))

print(fit.partitions[["cell", "P4", "P5"]])
print(fit.scores.loc[fit.scores["is_max"]])
print(fit.intervals.query("partition in ['P4', 'P5', 'P8']"))
```

Simple Louvain finds **12 distinct clusterings**. Look at `cell7`. In P4 it groups with `cell8`. In P5 it joins `cell6`. Both solutions have three clusters. P5 has the highest classical modularity (0.40916).

| Clustering | Resolutions that produce it |
| --- | --- |
| P4 | `729/938 ≤ r < 81/92` |
| P5 | `81/92 ≤ r < 243/136` |
| P8 | Only `r = 45/17` |

For P8, both ends of the interval are equal and included. Even a grid with steps of 0.05 up to 3 misses this five-cluster result.

To apply your own score, take one column of `fit.partitions` at a time, skipping `cell`. `fit.scores` reports decimal and exact modularity and flags all tied maxima. `fit.recommendation` gives the earliest resolution attaining the maximum, or a representative value if the first winning interval excludes its lower endpoint.

## Limit the search

```python
small = enumerate_louvain(snn, cell_names=cells, k=k, weights="jaccard",
                          r_max=1, max_clusters=3, workers=2)
print(small.intervals)
```

This returns five clusterings. The message about the range `[0, 1]` confirms your limit.

| Setting | How to choose it |
| --- | --- |
| `r_max` | Search from 0 through this value. The default is infinity. Use a string such as `"1/3"` for an exact fraction. |
| `max_clusters` | Keep up to this many clusters (default 101). A low cap can help Simple skip work. The Python Seurat engine applies it to the final results. |
| `workers` | Try 2 or 4 for a larger graph. Use 1 for a single thread. |

Set both limits to `float("inf")` to retain all cluster counts over the full nonnegative range supported by the algorithm.

## Use Seurat Louvain or Leiden

Choose `1` for Louvain, `2` for Louvain with multilevel refinement or `4` for Leiden, as in Seurat 5.5 `FindClusters()`. `resolution` looks up a result on the path. `r_max` limits the search.

```python
def cluster_at(algorithm):
    return enumerate_louvain(
        snn, cell_names=cells, k=k, weights="jaccard",
        louvain_engine="seurat", max_clusters=float("inf"),
        seurat_control={"algorithm": algorithm, "resolution": 0.8,
                        "random_seed": 0, "n_iter": 10},
    )

louvain = cluster_at(1)
refined = cluster_at(2)
leiden = cluster_at(4)
print(louvain.queries)
print(leiden.query_idents)
```

`queries` links each requested resolution to a clustering. `query_idents` gives the labels for each cell. `raw` contains the results before singleton handling. To query multiple resolutions, pass `"resolution": ["1/2", "4/5"]`. IDs such as P3 are local to one run. Compare memberships across runs.

<details>
<summary>Match your Seurat settings</summary>

- **Louvain** · Match the graph, cell order, `random_seed`, `n_start`, `n_iter`, `group_singletons` and `modularity_fxn`. The second modularity function limits the range to [0, 1]. Dotted names such as `n.start` also work.
- **Leiden** · MML follows Seurat's `leidenbase` modularity route (RBConfiguration). Each positive entry becomes a directed unit edge. Classical modularity uses the weighted graph without self-loops. Seeds below 1 map to 1. You can supply `initial_membership` (starting at 1) and `node_sizes` in cell order. The igraph backend and CPM objective are unsupported.

MML uses exact arithmetic. Near a tie, a floating-point Seurat run may give a different result.

</details>

## Use your own graph and save the labels

**SciPy.** Replace `snn` with a symmetric, nonnegative sparse matrix or dense array. Keep rows and columns in the same cell order. Use unique cell names and the actual neighbor count `k` used to construct the graph. Reordering cells can change the result.

**AnnData.** Run `python -m pip install anndata` in the terminal. You can practice with the same ten cells.

```python
import anndata as ad
import pandas as pd

adata = ad.AnnData(obs=pd.DataFrame(index=cells))
adata.obsp["RNA_snn"] = snn
```

For your own data, replace the two `adata` lines above with `adata = ad.read_h5ad("cells.h5ad")`. Check `list(adata.obsp)` for the SNN key and update `graph` and `k` below. Scanpy's `connectivities` may come from a different graph construction.

```python
result = enumerate_louvain(adata, graph="RNA_snn", k=k)
result.store(adata)
best = result.scores.loc[result.scores["is_max"], "partition"]
print(best.tolist())
```

The example has one winner, P5. Save its labels in `adata.obs`. If several solutions tie, inspect them and replace the first line with your choice, such as `chosen = "P5"`. If `best` is empty, check the limits and graph before saving.

```python
chosen = best.item()
adata.obs["mml_group"] = result.partitions[chosen].astype("category")
adata.write_h5ad("cells_with_mml.h5ad")
```

`result.store(adata)` keeps the tables, settings and any projected graph in `adata.uns["mml"]`. After reopening the file, use `import json` and `json.loads(adata.uns["mml"]["settings_json"])` to inspect the settings.

<details>
<summary>Choosing graph weights</summary>

- `weights="auto"` maps positive off-diagonal weights to a bounded Jaccard table. Inspect `result.settings["auto_weights"]` for the table and error, and `result.auto_graph` for the projected graph.
- `weights="jaccard"` requires strict agreement with Jaccard weights for the supplied `k`.
- `weights="stored"` uses the stored double-precision weights exactly. Omit `k`.

</details>

<details>
<summary>Parallel work and timing</summary>

Simple uses `split_points="auto"` to choose starting ranges. Pass a sequence for manual cuts or `None` for one range. Seurat starts with cuts at 0.5, 1 and 2 within the search range.

With multiple workers, at least 128 cells and 1,024 edges in components requiring a search, Simple samples up to 4,096 positive edges. Quantiles of singleton thresholds within the search range yield up to 16 initial ranges. Repeated thresholds can reduce that count. Small graphs, one worker or integer totals of at least 256 bits start with one range. Workers share unfinished branches and retain cell memberships, the next visit and interval endpoints.

```python
plan = fit.settings["search_plan"]
print(plan["initial_plan"]["split_points"])
print(plan["scheduler"]["branch_jobs"])
print(plan["scheduler"]["worker_busy_seconds"])
```

`root_threshold_stays` and `root_multicell_stays` count visits where Simple proves a cell will stay throughout a range. Worker time includes scoring. Total elapsed time also includes graph conversion, startup and table construction. The C++ worker runs locally and exchanges arrays through a private temporary directory.

</details>

<details>
<summary>Check the installation against the R reference</summary>

```python
from mml_clustering import verify_example

ten = verify_example("ten_cells")
hesc = verify_example("hesc")
print(len(hesc.scores), len(hesc.intervals))
```

These checks compare memberships, boundaries, scores and recommendations for all cluster counts. The 498-cell example gives 975 clusterings over 992 intervals. The default cap of 101 retains 303 clusterings. [Validation](validation/README.md) · [Lean proofs of Simple coverage and the polynomial bound](../proofs/README.md)

</details>

Developed by Junbo Wang, Guobin Li, and Jianyou Liao. [GPL-3.0 license](COPYING)

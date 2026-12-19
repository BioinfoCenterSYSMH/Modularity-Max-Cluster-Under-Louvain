# MML for Python

**English** · [简体中文](README.zh-CN.md) · [MML overview](../README.md)

## Memory-aware preview 0.3.1b15

Install the Windows x64 wheel with `python -m pip install ./mml_clustering-0.3.1b15-py3-none-win_amd64.whl`. The earlier install links below refer to earlier builds. The example and resource limits in the b14 section also apply to this version.

For a finite Simple Louvain range, pass the same `r_max` to both the stand-alone planner and the enumeration. The latter automatically plans for the requested range.

```python
from mml_clustering import load_example, memory_plan, enumerate_louvain
from scipy.sparse import triu

g, names, k = load_example("hesc")
options = dict(r_max="1", workers=4, memory_limit_mb=2048)
print(memory_plan(g.shape[0], triu(g, k=1).nnz, **options))
result = enumerate_louvain(g, k=k, cell_names=names, max_clusters=float("inf"), **options)
print(result.settings["memory_plan"])
```

For a nonempty graph with n cells, m undirected non-loop edges and a finite positive resolution limit r, the initial output scenario uses `5 * min(n, ceil(sqrt(n)) + ceil(2*m*r/n))` partitions. This heuristic borrows the mean degree as a scale for the width of the search and allows extra partitions near zero. For a full path it uses 5n. Zero resolution and edgeless Simple queries use one. Supply `expected_partitions` to replace the scenario. Only the measured guard and retries respond to actual pressure. An unexpectedly complex interval may require a smaller tile.

Each disk tile can add one worker after a successful run if the observed peak plus a 25% cushion, the next output estimate and a full extra worker fit the planning allowance. A failed attempt lowers the worker ceiling for the remaining tiles. Compatible run histories can still inform the choice. The planner checks the task, resource settings and recorded calls, then ignores invalid measurements. The native scanner retains exact interval endpoints even when two values round to the same float. Disk mode now handles rational endpoints longer than Python's default integer-string limit without changing global interpreter settings.

## Memory-aware preview 0.3.1b14

Install the matching local wheel with `python -m pip install ./mml_clustering-0.3.1b14-py3-none-win_amd64.whl` on Windows x64. Build from this source with `python -m pip install .` on a system with a C++17 compiler and Boost headers including Boost.JSON. The older release links below remain available for reproducing earlier runs.

```python
from mml_clustering import load_example, memory_plan, enumerate_louvain, open_result
from scipy.sparse import triu
g, cells, k = load_example("hesc")
print(memory_plan(g.shape[0], triu(g, k=1).nnz, workers=4, memory_limit_mb=1024))
options = dict(k=k, cell_names=cells, workers=4, max_clusters=float("inf"),
               memory_limit_mb=1024, output_dir="results")
a = enumerate_louvain(g, **options)
print(a.settings["memory_plan"])
b = enumerate_louvain(g, storage="disk", **options)
saved = open_result(b.settings["disk_directory"])
print(saved.partitions["P1"])
c = enumerate_louvain(g, history=[x.settings["memory_plan"] for x in (a,b)], **options)
```

The planner counts undirected off-diagonal edges, considers visible RAM, process limits, CPU quotas and the optional **additional** budget in MiB, and reserves 20% for planning. The default output scenario has five partitions per cell on a nonempty graph. `expected_partitions` changes only the estimate. The actual number of partitions may be larger. The default `storage="auto"` prefers RAM when the estimate fits. With compatible past results, MML picks the lowest median measured time among worker counts and storage modes whose sampled peaks fit. Actual speed and peak memory vary.

Simple Louvain also supports ordered disk tiles. Initial cuts combine edge thresholds and interval widths, or earlier tile times and column counts. `disk_parts` sets a target count. At each tile MML reviews available memory, adjusts worker count and retries under pressure, first with fewer workers and then with smaller intervals. The merge checks full membership bytes, exact fractions and endpoint ownership. A read-only memory map backs the membership columns. Keep the new result folder while using them. Converting all columns at once can allocate the full table. Score and interval metadata stay in memory. A completed directory can be reopened.

Seurat and Leiden keep raw and final matrices in RAM and support worker reductions. Select `storage="memory"` to require RAM for any engine. The dedicated worker uses a Windows process commit limit or Linux address-space limit where supported, with sampled monitoring. Python allocations, hidden limits and changes in other jobs can still cause memory pressure. Check `settings["memory_plan"]` for measured runs, guards and retries.

## Earlier release guide

**Which cells change groups when you change the resolution?** This extra exercise uses ten cells included in MML, so there is no dataset to download. Run `enumerate_louvain()`, compare two ways to split the cells into three groups, and save the labels for one of them.

To see the results on a larger dataset, try the [498-cell Scanpy tutorial](../docs/examples/python.md).

## Install

Use Python 3.10 or later. Open PowerShell on Windows x64 or a terminal on Linux x86-64 (glibc 2.28+). Run this command there. The [package list](wheels.txt) selects the wheel for your system and checks its hash.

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

## 1. Start Python and look at the input

In the same terminal, type `python` and press Enter. When you see `>>>`, you can enter Python code. If you use `python3`, use it for installation too. In a notebook, run code in cells using the environment where you installed MML.

Run the Python blocks **in order, in the same session**. Each output block shows what to expect. Copy only the code. `print()` displays a value.

```python
from mml_clustering import load_example, enumerate_louvain

# snn (scipy.sparse.csr_matrix) holds the connections between cells.
# cells (list of str) names the cells in the order of the matrix rows and columns.
# k (int) is the number of neighbors used to build the graph.
snn, cells, k = load_example("ten_cells")
print(snn.shape)
print(cells[:3])
print(k)
```

```text
(10, 10)
['cell1', 'cell2', 'cell3']
3
```

The first line imports two functions. **`load_example()` only loads data.** The three names to the left of `=` hold the three things it returns.

| Name | What it contains |
| --- | --- |
| `snn` | A shared nearest neighbor (SNN) graph stored as a SciPy sparse matrix. Both rows and columns are cells. Each entry describes how strongly two cells are connected. `(10, 10)` means ten cells on both axes. |
| `cells` | The cell names in matrix order. `cells[:3]` shows just the first three names. |
| `k` | The number of neighbors used to build the graph. Here it was 3. We have yet to determine how many clusters there are. |

## 2. Run the clustering search

```python
# fit (MMLResult) holds the clustering results and settings for this run.
fit = enumerate_louvain(
    snn,
    cell_names=cells,
    k=k,
    weights="jaccard",
    r_max=float("inf"),
    max_clusters=float("inf"),
)
print(type(fit).__name__)
# fit.scores (pandas.DataFrame) has one row of scores per clustering.
# fit.settings (dict) records the settings used, including the neighbor count.
print(len(fit.scores))
```

```text
MMLResult
12
```

The first argument is the graph. The other arguments have names. For example, in `cell_names=cells`, the left side is the input MML expects and the right side is your list of names. In `k=k` both names happen to be the same.

`weights="jaccard"` checks that the graph weights match Jaccard similarities for this `k`. With both limits set to `float("inf")` (infinity), the default Simple Louvain algorithm searches all nonnegative resolutions and keeps every cluster count.

**`fit` is the name we gave the result.** Its type is `MMLResult`. Use a dot to open a part of it. For example, `fit.scores` is a pandas DataFrame, a table with rows and columns. `len(fit.scores)` counts its rows. There are **12 different clusterings** of these ten cells.

| What do you want to know? | Where to look |
| --- | --- |
| Which clustering scores highest? | `fit.scores` has one row per clustering. |
| Which group is each cell in? | `fit.partitions` has one row per cell and a column for each clustering. |
| Which resolutions give that result? | `fit.intervals` has one row per interval. A clustering can occur in several intervals. |
| Which resolution can I use for a top-scoring clustering? | `fit.recommendation` gives a representative clustering and resolution. |
| Which settings were used? | `fit.settings` is a dictionary of named values. Try `print(fit.settings["k_used"])`. |

## 3. Read the scores and compare cells

`.head()` shows the first five rows. The numbers at the far left count rows from zero. Use the names P1, P2 and so on to follow a clustering across tables.

```python
print(fit.scores.head())
```

```text
  partition  n_clusters  modularity modularity_exact  is_max
0        P1           1    0.000000                0   False
1        P2           2    0.388889             7/18   False
2        P3           2    0.373952       4907/13122   False
3        P4           3    0.405807        1775/4374   False
4        P5           3    0.409160       5369/13122    True
```

Each `partition` is one complete way to group the cells. `n_clusters` counts its groups. `modularity` is the classical modularity score, and `modularity_exact` gives it as a fraction. A higher score favors groups with more internal connections than expected under the modularity model.

`is_max` is `True` for every highest-scoring clustering. Use it to select rows from **the whole table**, then read the `partition` column.

```python
# best (pandas.Series) lists the IDs of all clusterings tied for the highest score.
best = fit.scores.loc[fit.scores["is_max"], "partition"]
print(best.tolist())
```

```text
['P5']
```

P5 has the highest score, 0.409160. Both P4 and P5 have three groups. Select these columns and look at the first eight cells.

```python
# fit.partitions (pandas.DataFrame) gives each cell's group in each clustering.
print(fit.partitions[["P4", "P5"]].head(8))
```

```text
       P4  P5
cell1   1   1
cell2   1   1
cell3   1   1
cell4   1   1
cell5   2   2
cell6   2   2
cell7   3   2
cell8   3   3
```

Follow **cell7**. In P4 it belongs to group 3 with cell8. In P5 it joins group 2 with cell6. The group count stays the same.

## 4. Find the resolutions for a clustering

```python
# fit.intervals (pandas.DataFrame) links each resolution interval to a clustering.
print(fit.intervals.head())
```

```text
  partition    lower    upper  lower_closed  upper_closed  n_clusters
0        P1        0      2/9          True         False           1
1        P2      2/9  162/371          True         False           2
2        P3  162/371  729/938          True         False           2
3        P4  729/938    81/92          True         False           3
4        P5    81/92  243/136          True         False           3
```

Read the P5 row. `lower` and `upper` give the endpoints. `True` means the endpoint belongs to this row. `False` means it is excluded. P5 starts **at** 81/92 and ends **just before** 243/136. For example, resolution 1 gives P5.

Now select just the row for P8. In Python, `==` checks for a match.

```python
print(fit.intervals.loc[fit.intervals["partition"] == "P8"])
```

```text
  partition  lower  upper  lower_closed  upper_closed  n_clusters
7        P8  45/17  45/17          True          True           5
```

Both endpoints are 45/17 and both are included. **P8 occurs at exactly one resolution.** Steps of 0.05 would miss it even if you searched through 3.

```python
# fit.recommendation (pandas.DataFrame) gives a top clustering and a resolution
# that produces it. Each .item() extracts one value from this one-row table.
print(fit.recommendation["representative_partition"].item())
print(fit.recommendation["representative_resolution"].item())
```

```text
P5
81/92
```

Here the earliest resolution giving a maximum score is 81/92. If the first winning interval excludes its lower endpoint, the recommendation gives a representative value within the interval. For a score of your own, take one column of labels at a time, such as `fit.partitions["P5"]`. [Compare five scoring methods on 498 cells](../docs/hesc/methods.md)

## 5. Save your results

The first line below imports a tool for working with files. `Path.cwd()` prints the folder the CSV files will go into. Choose new filenames if you want to keep existing files. `index=False` omits the extra row index. The `cell` column retains the names.

```python
from pathlib import Path

# Path.cwd() returns a Path object for the folder where the files will be saved.
print(Path.cwd())
fit.partitions[["cell", "P5"]].to_csv("mml_p5.csv", index=False)
fit.scores.to_csv("mml_scores.csv", index=False)
fit.intervals.to_csv("mml_intervals.csv", index=False)
```

Open `mml_p5.csv` in a spreadsheet to see each cell and its group. The other two files contain scores and intervals for all 12 clusterings.

## 6. Reduce the search time

Suppose you only care about resolutions from 0 through 1 and at most three groups. Save this run as `small` so you can still inspect `fit`.

```python
# small (MMLResult) holds the results of the search with both limits applied.
small = enumerate_louvain(
    snn, cell_names=cells, k=k, weights="jaccard",
    r_max=1, max_clusters=3, workers=2,
)
print(len(small.scores))
```

```text
5
```

The message about `[0, 1]` confirms the requested range. Five clusterings meet these limits. P8 falls outside both limits.

| Setting | How to choose it |
| --- | --- |
| `r_max` | The upper resolution, included in the search. The default is infinity. Use a string such as `"1/3"` for an exact fraction. |
| `max_clusters` | Maximum groups in a returned clustering, default 101. A lower cap can help Simple skip work. The Python Seurat engine filters the final results. |
| `workers` | Number of computing threads. Try 2 or 4 on a larger graph. Use 1 to run on a single thread. |

## 7. Use Seurat Louvain or Leiden

Use the same graph and set `louvain_engine="seurat"`. Choose the algorithm you would use in Seurat 5.5. You can search all nonnegative resolutions without choosing a value first. The default cap of 101 clusters includes all possible counts on this ten-cell graph.

### Louvain

Use algorithm 1 for Louvain or 2 for Louvain with multilevel refinement. Count the rows in `scores`, then select the rows marked `is_max` to see all winners.

```python
# louvain (MMLResult) collects all eligible Seurat Louvain clusterings.
# seurat_control is a dict. Its algorithm entry selects the method.
louvain = enumerate_louvain(
    snn, cell_names=cells, k=k,
    louvain_engine="seurat",
    seurat_control={"algorithm": 1},
)
print(len(louvain.scores))
print(louvain.scores.loc[louvain.scores["is_max"]])
```

```text
8
  partition  n_clusters  modularity modularity_exact  is_max
3        P4           3     0.40916       5369/13122    True
```

MML found eight distinct clusterings. P4 has the highest classical modularity. Use `print(louvain.partitions["P4"])` to see each cell's group and `print(louvain.intervals)` to see where the solution occurs.

### Leiden

Change the algorithm number to 4.

```python
# leiden (MMLResult) collects the Leiden clusterings for the same graph.
leiden = enumerate_louvain(
    snn, cell_names=cells, k=k,
    louvain_engine="seurat",
    seurat_control={"algorithm": 4},
)
print(len(leiden.scores))
print(leiden.scores.loc[leiden.scores["is_max"]])
```

```text
7
  partition  n_clusters  modularity modularity_exact  is_max
3        P4           3     0.40916       5369/13122    True
4        P5           3     0.40916       5369/13122    True
```

Leiden found seven clusterings. Two tie for the highest modularity. Compare the two columns with `print(leiden.partitions[["P4", "P5"]])`. Each run assigns its own P numbers. Compare the memberships when you switch algorithms. The `raw` field keeps the results before singleton handling.

<details>
<summary>Optional · How does my previous resolution compare?</summary>

Suppose you previously used 0.8 in Seurat. MML includes a lookup at 0.8 by default. Run `print(louvain.queries)` to see that 0.8 (4/5) gives P3. In this run P4 has higher modularity. `print(louvain.query_idents.head())` shows the first few cell labels at the queried value.

To look up other values, add `"resolution": ["1/2", "4/5"]` to `seurat_control`. Use `"resolution": None` to skip lookups. These options leave the enumeration unchanged. Only `r_max` sets the upper limit on the requested resolution range.

</details>

<details>
<summary>Match your Seurat settings</summary>

- **Louvain** · Match the graph, cell order, `random_seed`, `n_start`, `n_iter`, `group_singletons` and `modularity_fxn`. The second modularity function limits the range to [0, 1]. Dotted names such as `n.start` also work.
- **Leiden** · MML follows Seurat's `leidenbase` modularity route (RBConfiguration). Each positive entry becomes a directed unit edge. Classical modularity uses the weighted graph without self-loops. Seeds below 1 map to 1. You can supply `initial_membership` (starting at 1) and `node_sizes` in cell order. The igraph backend and CPM objective are unsupported.

MML uses exact arithmetic. Near a tie, a floating-point Seurat run may give a different result.

</details>

## 8. Use your own graph or an AnnData file

**SciPy or NumPy.** In step 2, replace `snn` with your own cell-by-cell graph. A gene expression matrix has different axes and cannot be used here directly. Supply a nonempty, symmetric sparse matrix or dense array with finite, nonnegative weights. Keep rows and columns in the same cell order and supply one unique name per cell. Reordering cells can change the result. Use the neighbor count that built your graph.

**AnnData (optional).** In a second terminal using the same Python environment, run `python -m pip install anndata`. Back in the original Python session, put the ten-cell graph in a practice object.

```python
import anndata as ad
import pandas as pd

# adata (anndata.AnnData) keeps the cell information and graph together.
# adata.obs (pandas.DataFrame) has one row per cell.
adata = ad.AnnData(obs=pd.DataFrame(index=cells))
# adata.obsp is a mapping of names to cell-by-cell matrices. Name this graph RNA_snn.
adata.obsp["RNA_snn"] = snn
print(list(adata.obsp))
```

```text
['RNA_snn']
```

For a real file, replace the two lines starting with `adata` with `adata = ad.read_h5ad("cells.h5ad")`. `list(adata.obsp)` shows the available cell-by-cell matrices. Set `graph` below to the name of the SNN you actually built. Replace `k` with your own neighbor count. Scanpy's `connectivities` can use a different graph construction. Check the weight options below if your graph does not use Jaccard similarities.

```python
# result (MMLResult) holds the search results for the graph stored in adata.
result = enumerate_louvain(adata, graph="RNA_snn", k=k, weights="jaccard")
# adata.uns["mml"] becomes a dict of result tables and settings.
result.store(adata)
# winners (pandas.Series) contains every top-scoring clustering ID for this graph.
winners = result.scores.loc[result.scores["is_max"], "partition"]
print(winners.tolist())
```

```text
['P5']
```

AnnData provides cell names automatically through `adata.obs_names`. `result.store(adata)` puts the tables, settings and any projected graph in `adata.uns["mml"]`. Call it before reordering or filtering cells.

The example has one winner, P5. For your own run, choose a name from the printed list. If several tie, compare their memberships. If none appear, check the graph and search limits first.

```python
# chosen (str) names the clustering whose labels you want to save.
chosen = "P5"
# labels (pandas.Series) maps each cell name to its group in the chosen clustering.
labels = result.partitions.set_index("cell")[chosen]
# adata.obs_names (pandas.Index) gives the cell order for the new group column.
# mml_group is a categorical pandas.Series. Group numbers label categories.
adata.obs["mml_group"] = labels.reindex(adata.obs_names).astype("category")
print(adata.obs[["mml_group"]].head())
print(adata.obs["mml_group"].isna().sum())
```

```text
      mml_group
cell1         1
cell2         1
cell3         1
cell4         1
cell5         2
0
```

`set_index("cell")` uses each cell name to look up its group. `reindex(adata.obs_names)` lines up the labels with the rows of your object. The final number counts missing labels. If it is greater than zero, check the names before saving.

Choose an unused filename to keep the original file intact.

```python
adata.write_h5ad("cells_with_mml.h5ad")
```

After reopening, `import json` and `json.loads(adata.uns["mml"]["settings_json"])` let you inspect the settings.

<details>
<summary>Choosing graph weights</summary>

- `weights="auto"` maps positive off-diagonal weights to a bounded Jaccard table. For a run saved as `auto_fit`, inspect `auto_fit.settings["auto_weights"]` for the table and error, and `auto_fit.auto_graph` for the projected graph.
- `weights="jaccard"` requires strict agreement with Jaccard weights for the supplied `k`.
- `weights="stored"` uses the stored double-precision weights exactly. Omit `k`.

</details>

<details>
<summary>Parallel work and timing</summary>

Simple uses `split_points="auto"` to choose starting ranges. Pass a sequence for manual cuts or `None` for one range. Seurat starts with cuts at 0.5, 1 and 2 within the search range.

With multiple workers, at least 128 cells and 1,024 edges in components requiring a search, Simple samples up to 4,096 positive edges. Quantiles of singleton thresholds within the search range yield up to 16 initial ranges. Repeated thresholds can reduce that count. Small graphs, one worker or integer totals of at least 256 bits start with one range. Workers share unfinished branches and retain cell memberships, the next visit and interval endpoints.

```python
# plan (dict) records how Simple divided the search among workers.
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

# ten and hesc are MMLResult objects for the two built-in verification datasets.
ten = verify_example("ten_cells")
hesc = verify_example("hesc")
print(len(hesc.scores), len(hesc.intervals))
```

These checks compare memberships, boundaries, scores and recommendations for all cluster counts. The 498-cell example gives 975 clusterings over 992 intervals. The default cap of 101 retains 303 clusterings. [Validation](validation/README.md) · [Lean proofs of Simple coverage and the polynomial bound](../proofs/README.md)

</details>

Developed by Junbo Wang, Guobin Li, and Jianyou Liao. [GPL-3.0 license](COPYING)

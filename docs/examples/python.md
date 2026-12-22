# Cluster 498 cells with MML and Scanpy in Python

[简体中文](python.zh-CN.md) · [MML home](../../README.md) · [Same example in R](r.md) · [Full script](first-run.py)

Which cells split apart when you go from eight to nine clusters? Start with a shared nearest neighbor (SNN) graph, let MML list the possible clusterings, choose one by modularity and compare the two on a plot.

[Install](#install) · [Run the script](#run) · [Plot](#plot) · [Choose a metric](#geometry) · [Save time](#limits) · [Seurat Louvain and Leiden](#seurat) · [Use your data](#own)

<a id="install"></a>

## Install MML for Python

Use Python 3.10+ on Windows x64 or Linux x86-64 (glibc 2.28+). No R installation is needed. We tested the full example on Windows 11 x64 with CPython 3.12.7, mml-clustering 0.3.1b13, Scanpy 1.12.6 and scikit-learn 1.10.0.

Open a terminal in an empty folder. To keep the packages separate, run `python -m venv .venv`. If you start Python with `python3` on Linux, use `python3 -m venv .venv`. Activate the environment with `.\.venv\Scripts\Activate.ps1` in PowerShell or `source .venv/bin/activate` in Bash. If PowerShell blocks activation, replace `python` in the following commands with `.\.venv\Scripts\python.exe`.

**For the [homepage check](https://bioinfocentersysmh.github.io/Modularity-Max-Cluster-Under-Louvain/#code)**, install MML and its runtime dependencies with this command. The release tag `v0.3.1.9080` pins the wheel list. The Python package has its own version, `0.3.1b13`. [Other installation options](../../python/README.md)

```sh
python -m pip install -r https://raw.githubusercontent.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/v0.3.1.9080/python/wheels.txt
```

**For the plots and scores in this tutorial**, also install Scanpy and scikit-learn in the same environment.

```sh
python -m pip install scanpy scikit-learn
```

<a id="run"></a>

## Run the full example

First [install MML, Scanpy and scikit-learn](#install). Download [first-run.py](first-run.py) using GitHub’s **Download raw file** button. Save it in the folder you prepared for Python or a new empty folder, separate from any R run. Open a terminal there and use the Python environment with MML installed.

```sh
python first-run.py
```

The first run needs access to GitHub. Expect **975 clusterings in 992 intervals**, two plots (`mml-P6.png` and `mml-P8.png`) and a count of **20 cells** moving from group 7 to group 9. The script saves the images in the current folder and continues through the scoring and algorithm examples. It keeps any existing PNGs with those names. Use a new folder for fresh plots.

**To work step by step**, open a notebook with the same Python environment or enter `python` in the terminal. Run the following blocks in one session. At the `>>>` prompt, keep the blank lines after indented blocks and press Enter on an empty line if you still see `...`. The `text` blocks show the expected output.

## 1. Open the example and check the graph

The [example file](../hesc/README.md) contains a graph for clustering, ten principal components for scoring and UMAP coordinates for plotting. The first run downloads `mml-hesc-9b553c2.h5ad` into the current folder. Later runs reuse the file. The code [checks the file](../hesc/README.md#checksums) before reading it each time.

```python
from hashlib import sha256
from pathlib import Path
from urllib.request import urlretrieve

import scanpy as sc
import matplotlib.pyplot as plt
from mml_clustering import enumerate_louvain

# url is a string giving the download address.
url = "https://raw.githubusercontent.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/9b553c25c2057c2d5b9ffee9b991c1ead2575253/docs/hesc/hesc.h5ad"
# path is a Path object. Keep a separate copy for this data version.
path = Path("mml-hesc-9b553c2.h5ad")
if not path.exists():
    _ = urlretrieve(url, path)

# expected is the SHA-256 string for this file. Check it before loading.
expected = "b0ff80fbf54fa72fe4878a9a22a51c1d8d46946cd0282e14fa0cbc5ed36e324d"
if sha256(path.read_bytes()).hexdigest() != expected:
    raise ValueError("File mismatch. Run this example in an empty folder.")

# adata is an AnnData object containing the cells, graph and coordinates.
adata = sc.read_h5ad(path)
print(list(adata.obsp))
print(adata.obsp["RNA_snn"].shape)
```

```text
['RNA_snn']
(498, 498)
```

The graph is called `RNA_snn`. Its 498 rows and 498 columns refer to the same cells. Each entry describes how strongly a pair of cells is connected through shared neighbors.

## 2. Run `enumerate_louvain()` and open the results

Give MML the AnnData object `adata` and the graph name. This graph was built with `k = 20` neighbors per cell. `weights = "jaccard"` checks the edge weights against that neighbor count. Set both limits to infinity to search all nonnegative resolutions and keep all cluster counts with Simple Louvain.

```python
# fit is an MMLResult object with four pandas DataFrames and a settings dict.
fit = enumerate_louvain(
    adata, graph="RNA_snn", k=20, weights="jaccard",
    r_max=float("inf"), max_clusters=float("inf"),
)
print(type(fit).__name__)
# scores has one row per clustering. intervals has one per resolution interval.
print(len(fit.scores))
print(len(fit.intervals))
```

```text
MMLResult
975
992
```

`enumerate_louvain()` returns an **MMLResult** object directly. We call it `fit`. Use a dot to open one of its fields. We found **975 different clusterings in 992 intervals**. A clustering can occur in several intervals.

| Open | Type | What it tells you |
| --- | --- | --- |
| `fit.scores` | pandas DataFrame | One row per clustering, with its cluster count and score |
| `fit.partitions` | pandas DataFrame | One row per cell, with one label column per clustering |
| `fit.intervals` | pandas DataFrame | Which resolutions give each clustering |
| `fit.recommendation` | pandas DataFrame | A top-scoring solution and a resolution that produces it |
| `fit.settings` | dict | The graph, neighbor count and other settings |

## 3. Pick a clustering by modularity

Use `head(6)` to preview six rows. Read the `partition` column for the solution ID and `n_clusters` for the number of groups.

```python
# scores is a pandas DataFrame with four columns from fit.scores.
scores = fit.scores[["partition", "n_clusters", "modularity", "is_max"]]
print(scores.head(6))
```

```text
  partition  n_clusters  modularity  is_max
0        P1           3    0.361003   False
1        P2           4    0.668051   False
2        P3           5    0.734771   False
3        P4           6    0.810884   False
4        P5           7    0.842510   False
5        P6           8    0.863349    True
```

**P6 is the sixth solution and contains eight clusters.** Its `is_max` flag means that its classical modularity is highest across all 975 solutions. Use `scores[scores["is_max"]]` to see every winner, including ties, even when the winner falls outside the preview.

```python
# Select the first maximum of classical modularity Q, here P6.
chosen = scores.loc[scores["is_max"], "partition"].iloc[0]
# fit.partitions is a DataFrame. Each row is a cell, each P column a clustering.
print(fit.partitions[[chosen]].head())
```

```text
                         P6
D2_25somitomere.p9c5r3    1
H7hESC.p7c8r3             2
D2_25somitomere.p9c10r6   3
Sclerotome.p2c2r2         4
DLL1PXM.p8c11r8           1
```

Each name identifies one cell. The first two cells belong to clusters 1 and 2 in P6. You can use these labels directly. To check the exact resolution intervals for P6, run `print(fit.intervals[fit.intervals["partition"] == chosen].to_string(index=False))`.

<a id="plot"></a>

## 4. Plot your chosen clustering with `sc.pl.umap()`

Take the column named by `chosen`. Match each label by cell name so that it goes to the right cell even if the rows move. Save the result as `mml_group`. The numbers below count cells in clusters 1 through 8.

```python
# labels is a pandas Series indexed by cell name, with one cluster number per cell.
labels = fit.partitions.set_index("cell")[chosen]
# mml_group is a categorical Series in adata.obs, the cell metadata DataFrame.
adata.obs["mml_group"] = labels.reindex(adata.obs_names).astype("category")
print(adata.obs["mml_group"].value_counts().sort_index().tolist())

# colors is a list of colors for clusters 1 to 9 in this example.
colors = ["#33A02C", "#6A3D9A", "#A6CEE3", "#E31A1C", "#B2DF8A",
          "#FB9A99", "#1F78B4", "#B15928", "#FF7F00"]
if labels.nunique() > len(colors):
    colors = None

# Save a PNG without waiting for a plot window to close. Return the Matplotlib Axes.
def save_umap(column, title):
    ax = sc.pl.umap(adata, color=column, palette=colors, size=14,
                    title=title, show=False)
    output = Path(f"mml-{title}.png")
    if output.exists():
        print("Kept existing", output)
    else:
        ax.figure.savefig(output, dpi=180, bbox_inches="tight", facecolor="white")
        print("Saved", output)
    plt.close(ax.figure)
    return ax

ax = save_umap("mml_group", chosen)
```

```text
[68, 51, 75, 62, 68, 55, 83, 36]
Saved mml-P6.png
```

Group 7 contains **83 cells**. To see where they go in P8, keep the graph and UMAP fixed and use a second column of labels.

**Why P8?** Classical modularity (Q) measures how much stronger the connections within groups are than expected by chance. It selects P6. The adjusted Rand index (ARI) measures agreement with the nine reference classes. In the `ARI_reference` column of the [score table](../hesc/partition-scores.csv), P8 ranks first (0.973899). P6 scores 0.930963. The script plots P8 based on this ranking and counts the cells that change groups. It does not recalculate ARI. [Scoring methods and data sources](../hesc/methods.md)

```python
# P8 has the highest reference ARI in docs/hesc/methods.md. This script does not compute ARI.
pair = fit.partitions.set_index("cell")[["P6", "P8"]]
adata.obs["mml_P8"] = pair["P8"].reindex(adata.obs_names).astype("category")
ax8 = save_umap("mml_P8", "P8")

# Count cells in P6 group 7 by their group in P8.
in7 = pair["P6"] == 7
stayed = (in7 & (pair["P8"] == 7)).sum()
moved = (in7 & (pair["P8"] == 9)).sum()
print(f"Highest Q: {chosen} ({scores['modularity'].max():.6f})")
print(f"P6 group 7 ({in7.sum()} cells) -> P8 group 7: {stayed}, group 9: {moved}")
print(f"Changed labels: {(pair['P6'] != pair['P8']).sum()} of {len(pair)}")
```

```text
Saved mml-P8.png
Highest Q: P6 (0.863349)
P6 group 7 (83 cells) -> P8 group 7: 63, group 9: 20
Changed labels: 20 of 498
```

| P6 · 8 clusters | P8 · 9 clusters |
| --- | --- |
| ![P6 shows 83 cells in blue in cluster 7](../hesc/scanpy-p6.png) | ![P8 assigns 20 of these cells to the orange cluster 9](../hesc/scanpy-p8.png) |

**UMAP of the same 498 cells.** Each dot represents a cell. The axes give its two UMAP coordinates and color indicates its cluster. Look at the upper left. Of the 83 cells in cluster 7 in P6, 63 stay blue and 20 form the orange cluster 9 in P8. All other clusters keep their members. [Code for the panel layout](../hesc/plot.py)

<a id="geometry"></a>

## 5. Choose a clustering with scikit-learn

How well separated are the clusters? Pass the **same cell coordinates** and **one column of cluster labels at a time** to [scikit-learn](https://scikit-learn.org/stable/modules/clustering.html#clustering-performance-evaluation). MML has already done the clustering. We measure distances in the ten principal components used to build the graph. The UMAP is for display.

### Decide which solutions to compare

Suppose you expect at most 12 groups. Keep candidates with 2 to 12 groups for this exercise. Adjust those limits to your question. The scores below require at least two clusters and fewer clusters than cells.

```python
import numpy as np
import pandas as pd
from sklearn import metrics

# X is a NumPy array with 10 PC coordinates per cell in AnnData order.
X = adata.obsm["X_pca"][:, :10]
# memberships is a DataFrame of cluster labels in the same cell order.
memberships = fit.partitions.set_index("cell").loc[adata.obs_names]
# candidates is a DataFrame of the clusterings you want to compare.
candidates = scores[scores["n_clusters"].between(2, 12)]
print(len(candidates))
if candidates.empty:
    raise ValueError("No candidates in this cluster range")
```

```text
27
```

These **27 candidates** come from the original 975. Filtering here saves scoring time. To reduce the search itself, [set limits before running MML](#limits).

### Score each candidate once

| Value of `metric` | What it rewards | Best value |
| --- | --- | --- |
| `"CH"` · Calinski–Harabasz | Large variation between clusters relative to variation inside them | Highest |
| `"DB"` · Davies–Bouldin | Compact clusters separated from their closest rivals | Lowest |
| `"silhouette"` · Mean silhouette | Cells closer to their own cluster than to the nearest alternative | Highest |

The three scikit-learn functions take the same two inputs. The loop keeps the partition ID alongside its scores so you can retrieve the labels later.

```python
# rows is a list. The loop adds one dictionary per candidate.
rows = []
for pid in candidates["partition"]:
    # pid is a string such as "P6". groups is a pandas Series of cluster labels.
    groups = memberships[pid]
    rows.append({
        "partition": pid,
        "CH": metrics.calinski_harabasz_score(X, groups),
        "DB": metrics.davies_bouldin_score(X, groups),
        "silhouette": metrics.silhouette_score(X, groups),
    })

# geometry is a DataFrame with one row per candidate and one column per score.
geometry = pd.DataFrame(rows)
print(geometry.head(6))
```

```text
  partition          CH        DB  silhouette
0        P1   67.422768  1.132114    0.210090
1        P2   86.408338  1.499900    0.299034
2        P3   87.315806  1.339873    0.294874
3        P4  120.436507  1.115891    0.409403
4        P5  147.716103  0.915944    0.467489
5        P6  172.760004  0.809900    0.521489
```

### Change one line to choose your metric

Start with `"CH"`. To switch scores, change only `metric` and rerun this block. Compare the original scores before rounding.

```python
# metric is a string. Try "CH", "DB" or "silhouette".
metric = "CH"
# valid is a DataFrame containing only finite scores for this metric.
valid = geometry[np.isfinite(geometry[metric])]
if valid.empty:
    raise ValueError("No finite scores for this metric")

# best is a number. Only DB is minimized among these three metrics.
best = valid[metric].min() if metric == "DB" else valid[metric].max()
# winners is a DataFrame that includes all ties.
winners = valid[valid[metric] == best]
print(winners["partition"].tolist())
# With a single winner, use its ID for plotting.
if len(winners) == 1:
    chosen = winners["partition"].iloc[0]
```

```text
['P6']
```

CH selects **P6**. Run only the first code block of [step 4](#plot) with the updated `chosen`. If there is a tie, set `chosen` to each winning ID in turn to compare them.

**Try a different question.** If you expect exactly nine clusters, replace `.between(2, 12)` with `.eq(9)` and repeat step 5. Six clusterings qualify. CH chooses P11 and DB chooses P7. Check the cells and markers where they disagree.

**Why set a range?** Across all 974 solutions with 2 to 497 clusters, DB favors P974. Of its 497 clusters, 496 contain a single cell. A low DB score alone cannot tell you whether these are meaningful cell types.

<a id="limits"></a>

## 6. Reduce the search time

Search up to resolution 1, keep at most eight clusters and use up to two workers. The range message confirms the limit.

```python
# small is an MMLResult object containing the limited search.
small = enumerate_louvain(
    adata, graph="RNA_snn", k=20, weights="jaccard",
    r_max=1, max_clusters=8, workers=2,
)
print(len(small.scores))
```

```text
6
```

Six solutions remain, including P6. You lose P8 because it requires a higher resolution and nine clusters. A lower `r_max` shortens the search. A lower `max_clusters` can also save work in Simple Louvain. The default cap is 101. In some Seurat modes, the cap filters results after the search.

<a id="seurat"></a>

## 7. Use Seurat Louvain or Leiden

Choose the algorithm you use in Seurat 5.5. **You can leave `resolution` out.** Here `r_max = 1` searches the entire range from 0 through 1 to keep the example short. Omit `r_max` to search all nonnegative resolutions with these settings. Set `max_clusters` to `float("inf")` to remove the default cap.

### Louvain

Use algorithm 1 for Louvain or 2 for Louvain with multilevel refinement.

```python
# lou is an MMLResult object. seurat_control is a dict of algorithm settings.
lou = enumerate_louvain(
    adata, graph="RNA_snn", k=20, weights="jaccard",
    r_max=1, workers=2, louvain_engine="seurat",
    seurat_control={"algorithm": 1},
)
print(len(lou.scores))
print(lou.scores.loc[lou.scores["is_max"], ["partition", "n_clusters", "modularity"]])
```

```text
6
  partition  n_clusters  modularity
5        P6           8    0.863349
```

### Leiden

Keep the graph and search range fixed and change the algorithm to 4.

```python
# lei is an MMLResult object. seurat_control is a dict of algorithm settings.
lei = enumerate_louvain(
    adata, graph="RNA_snn", k=20, weights="jaccard",
    r_max=1, workers=2, louvain_engine="seurat",
    seurat_control={"algorithm": 4},
)
print(len(lei.scores))
print(lei.scores.loc[lei.scores["is_max"], ["partition", "n_clusters", "modularity"]])
```

```text
7
  partition  n_clusters  modularity
6        P7           8    0.863349
```

Louvain found six solutions and Leiden found seven. Their modularity winners are P6 and P7 respectively. Each run numbers its own results. To plot the Leiden winner, set `fit = lei` and `chosen = "P7"` and repeat only the first code block of [step 4](#plot).

<details>
<summary>Which Seurat settings should I match?</summary>

- **Louvain** · Use the same SNN, cell order, seed, starts, iteration limit and singleton handling. The usual modularity function covers all nonnegative resolutions. Seurat's second modularity function is limited to [0, 1].
- **Leiden** · Algorithm 4 follows Seurat 5.5's `leidenbase` modularity route (RBConfiguration). Each positive SNN entry becomes a directed unit edge. The reported classical modularity uses the weighted graph without self-loops. The igraph backend and CPM are outside this model.

MML uses exact arithmetic. Near a tie, Seurat's floating-point calculation can choose a different group. Each run assigns its own partition IDs. Compare cell memberships across runs.

</details>

<a id="own"></a>

## Use your own data

Use the first code block of [step 4](#plot) to save your chosen partition. Skip the second block, which compares P6 and P8 on this specific example. Each run assigns its own IDs.

Replace `adata` with your AnnData object. Check `adata.obsp` for a Jaccard SNN and supply its neighbor count. Scanpy's `connectivities` can use different weights. The plot needs `adata.obsm["X_umap"]`. For scoring, use the PCs you used to build your graph. Remove `palette=colors` to let Scanpy choose a palette for a different number of groups.

[Use your own graph](../../python/README.md#8-use-your-own-graph-or-an-anndata-file) · [Extra practice with 10 built-in cells](../../python/README.md) · [Example data](../hesc/README.md)

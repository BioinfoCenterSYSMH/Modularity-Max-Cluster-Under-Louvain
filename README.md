# MML

**English** · [简体中文](README.zh-CN.md)　|　[R](#r) · [Python](#python) · [Proofs and runtime](#proofs-and-runtime) · [Downloads](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/latest)

## Tired of tuning the clustering resolution in single-cell RNA-seq?

Your markers suggest a small subtype. You try `resolution = 0.1, 0.2, …, 1` in Seurat. At one setting the cells merge into a larger group. At the next, they split across several clusters. Did you miss a useful grouping in between?

Trying `0.05, 0.10, 0.15, …, 1` doubles the number of runs. How small should the step be? And why stop at 1?

Consider the **498 cells** in MML’s human embryonic stem cell differentiation example. We kept the shared nearest neighbor (SNN) graph and the Simple Louvain algorithm fixed.

| Resolutions tested | Distinct clusterings |
| --- | ---: |
| 0.1, 0.2, …, 1 | 1 |
| 0.05, 0.10, …, 1 | 2 |
| Every resolution from 0 to 1 | **6** |
| Every nonnegative resolution, all cluster counts | **975** |

Both grids miss a five-cluster solution that appears near `0.012`. The clustering that best matches the nine reference classes appears around `2.9`. [Reproduce the comparison](docs/grid.md)

## Find the candidates, then choose among them

**MML lists every distinct clustering the selected algorithm can return as the resolution changes.** Start with the SNN graph that Seurat passes to `FindClusters()`. Keep the graph, cell order, algorithm settings and random seed fixed. MML gives you the assignment of each cell and the exact resolution ranges that produce it, including results that occur at a single point.

For the Louvain models [described below](#proofs-and-runtime), MML can cover $0 \le r < \infty$ in polynomial time. Set both `r_max` and `max_clusters` to infinity for full coverage. The default cluster cap is 101. For a Jaccard SNN, use `weights = "jaccard"` and the original neighbor count to check that the weights match. The default `"auto"` mode may approximate them.

Choose a score that reflects your question. MML computes **classical modularity** for each candidate. You can also use the memberships to calculate silhouette width or the Dunn index in a chosen embedding, apply CDI to expression counts, or score how well a set of markers separates the groups. Check the preferred direction of each score and inspect the leading candidates.

In the 498-cell example, modularity favors **8 clusters**. Agreement with the reference labels favors **9**. [Compare the scores and cell assignments](docs/hesc/methods.md)

## R

**Install MML 0.3.1.9080** with R 4.2 or later and a C++17 compiler. On Windows with R 4.6, use the prebuilt option below to skip compilation.

```r
install.packages("remotes")
remotes::install_github(
  "BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain",
  ref = "v0.3.1.9080", subdir = "MML", upgrade = "never"
)
```

<details>
<summary>Windows x64 with R 4.6 · Install without compiling</summary>

```r
install.packages(c("digest", "filelock", "Matrix", "parallelly",
                   "Rcpp", "SeuratObject", "withr"))
url <- "https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/download/v0.3.1.9080"
install.packages(paste0(url, "/MML_0.3.1.9080.zip"),
                 repos = NULL, type = "win.binary")
```

</details>

### Try ten cells

The package includes a small Seurat object. Copy these lines into R. No data download is needed.

```r
library(MML)
obj <- VerifyLouvainExample("ten_cells")
fit <- MMLResults(obj)

subset(fit$intervals, partition == "P8")
subset(fit$scores, is_max)
fit$partitions[, c("cell", "P4", "P5")]
```

You should see **12 clusterings**. P8 appears only at `45/17`. Both P4 and P5 have three clusters, but `cell7` switches groups. P5 has the highest modularity (0.40916). To save its labels in the Seurat object, run `obj$mml_group <- fit$partitions$P5`.

### Limit the search

If you only need up to three clusters and resolutions through 1, search that range with two workers. This example returns five clusterings.

```r
small <- EnumerateLouvain(obj, graph = "RNA_snn", k = 3L, weights = "jaccard",
                          r_max = 1, max_clusters = 3L, workers = 2L)
MMLResults(small)$intervals
```

`r_max` sets the upper endpoint. `max_clusters` sets the largest allowed cluster count and can help Simple skip work. To analyze your own object, replace `obj` with the result of `FindNeighbors()`, use the actual graph name and set `k` to the `k.param` used to build it.

### Use Seurat Louvain or Leiden in R

The examples above use Simple Louvain. To follow Seurat 5.5, switch the engine and choose the same algorithm as in `FindClusters()`. Use `1L` for Louvain, `2L` for Louvain with multilevel refinement or `4L` for Leiden.

```r
cluster_at <- function(algorithm) {
  out <- EnumerateLouvain(
    obj, graph = "RNA_snn", k = 3L, weights = "jaccard",
    louvain_engine = "seurat", max_clusters = Inf,
    seurat.control = list(algorithm = algorithm, resolution = 0.8,
                          random.seed = 0L, n.iter = 10L)
  )
  MMLResults(out)
}

louvain <- cluster_at(1L)
leiden  <- cluster_at(4L)
louvain$queries
leiden$query_idents
```

`resolution = 0.8` looks up one result on the path. It leaves the search range unchanged. `queries` identifies the clustering and `query_idents` gives each cell's label. For Seurat Louvain, set `keep.raw = FALSE` inside `seurat.control` if you only want final groups and want to filter by their count earlier. [R guide](MML/README.md)

## Python

The Python package `mml-clustering` (0.3.1b13) runs independently of R. With Python 3.10+ on Windows x64 or Linux x86-64 (glibc 2.28+), run this in a terminal. [Other platforms and source builds](python/README.md)

```sh
python -m pip install -r https://raw.githubusercontent.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/v0.3.1.9080/python/wheels.txt
```

### Run the same example

```python
from mml_clustering import load_example, enumerate_louvain

snn, cells, k = load_example("ten_cells")
fit = enumerate_louvain(snn, cell_names=cells, k=k, max_clusters=float("inf"))

print(fit.intervals.query("partition == 'P8'"))
print(fit.scores.loc[fit.scores["is_max"]])
print(fit.partitions[["cell", "P4", "P5"]])
```

The same 12 clusterings appear. Both endpoints of P8 are `45/17` and both are included. The column `fit.partitions["P5"]` gives the labels for the highest modularity solution.

### Reduce the work

```python
small = enumerate_louvain(snn, cell_names=cells, k=k, weights="jaccard",
                          r_max=1, max_clusters=3, workers=2)
print(small.intervals)
```

Both limits include their endpoints. Lower `r_max` to shorten the search. A smaller `max_clusters` can also save work in Simple. In the Python Seurat engine it filters the output. For all results use `r_max=float("inf")` and `max_clusters=float("inf")`.

### Use Seurat Louvain or Leiden in Python

Use the same algorithm numbers as in Seurat. Replace `1` with `2` for multilevel refinement. Both calls below query the clustering at 0.8.

```python
def cluster_at(algorithm):
    return enumerate_louvain(
        snn, cell_names=cells, k=k, weights="jaccard",
        louvain_engine="seurat", max_clusters=float("inf"),
        seurat_control={"algorithm": algorithm, "resolution": 0.8,
                        "random_seed": 0, "n_iter": 10},
    )

louvain = cluster_at(1)
leiden = cluster_at(4)
print(louvain.queries)
print(leiden.query_idents)
```

To use your own graph, pass a SciPy sparse matrix in cell order or an AnnData object with the SNN in `adata.obsp`. [Python and AnnData guide](python/README.md)

### Which Seurat settings should I match?

- **Louvain** · Use the same SNN, cell order, seed, starts, iteration limit and singleton handling. The usual modularity function covers all nonnegative resolutions. Seurat's second modularity function is limited to [0, 1].
- **Leiden** · Algorithm 4 follows Seurat 5.5's `leidenbase` modularity route (RBConfiguration). Each positive SNN entry becomes a directed unit edge. The reported classical modularity uses the weighted graph without self-loops. The igraph backend and CPM are outside this model.

MML uses exact arithmetic. Near a tie, Seurat's floating-point calculation can choose a different group. Each run assigns its own partition IDs. Compare cell memberships across runs.

## Proofs and runtime

**How can a finite search cover a continuous range?** When a cell compares two groups, each score is a straight line in the resolution. The preferred group can change where the lines cross. MML checks the crossing itself and the ranges on either side. That is how it finds P8 in the ten-cell example.

For Jaccard SNN graphs with a fixed neighbor count, the proofs bound both the number of possible crossings and the work between them by polynomials in the number of cells. Fix the ordering and tie rules, and for Seurat Louvain also fix the random seed, number of starts and iteration limit. The bounds describe the reference algorithms. Runtime on a particular graph depends on the search limits and the decisions that change.

[Simple Louvain proof](docs/MATHEMATICAL_PROOF.md) · [Seurat Louvain proof](docs/seurat/POLYNOMIAL.md) · [Lean proofs and Leiden model](proofs/README.md)

![MML runtime for 1,000 to 40,000 fibroblasts under four search settings](docs/benchmarks/runtime.en.png)

**How much time do the limits save?** On 40,000 cells, the full search averaged **5 h 40 min**. Keeping at most 101 clusters reduced the mean to **1 h 6 min**. Searching only through resolution 1 took **2 min 31 s** and excluded all results found only above 1.

MML Simple Louvain ran with eight workers on five SNN graphs per size from the [fibroblast atlas](https://doi.org/10.1038/s41586-021-03549-5). Times start after graph loading. Points show means and bars show one standard deviation. Both axes are logarithmic. [Measurements and settings](docs/benchmarks/README.md)

## Authors

[Junbo Wang](mailto:1124315977@qq.com) · [Guobin Li](mailto:434471183@qq.com) · [Jianyou Liao](mailto:liaojy3@mail.sysu.edu.cn)

All three authors take joint responsibility for the reported results. The manuscript is in preparation. Please contact the authors before citing this work.

[Get help](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/issues) · [Repository license](LICENSE) · [R license](MML/inst/COPYING) · [Python license](python/COPYING)

# MML Beta 5 enumerates exact Leiden resolution paths

[简体中文](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/blob/v0.3.1.9005-beta.5/README.zh-CN.md) · [Download the R package, source and Lean proof](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/tag/v0.3.1.9005-beta.5)

In Seurat mode, change `algorithm = 1L` to **`algorithm = 4L`** in `seurat.control` to switch from Louvain to Leiden. Beta 5 implements Seurat 5.5's default **leidenbase 0.1.36 / RBConfiguration** workflow with exact arithmetic. Given the SNN, seed and remaining settings, MML tracks the distinct raw partitions reached as resolution varies. Classical modularity is one optional score. Researchers can apply their own criteria to the resulting memberships.

## Install and run

On Windows x64 with R 4.6.x, download `SUNLouvainPath_0.3.1.9005.zip` from the release. Run this example in the download directory. The required R packages are Matrix, parallelly, Rcpp, SeuratObject and withr. Source installation also requires C++17 and BH. Here `obj` is a Seurat object with an `RNA_snn` graph.

```r
install.packages("SUNLouvainPath_0.3.1.9005.zip", repos = NULL, type = "win.binary")
library(SUNLouvainPath)

obj <- EnumerateLouvain(
  obj, graph = "RNA_snn", louvain_engine = "seurat",
  seurat.control = list(algorithm = 4L, resolution = c("1/2", "4/5"))
)
out <- SeuratObject::Tool(obj, slot = "SUNLouvainPath")
out$queries
out$raw$intervals
out$partitions
```

`resolution` adds queries at the specified points. The default `r_max = Inf` covers all nonnegative real resolutions, including isolated critical points. The default `max_clusters = 101` applies to final memberships after singleton handling. Use `Inf` to retain partitions of every size. The `out$raw` tables precede both singleton handling and filtering. Simple remains the default engine. Seurat algorithms 1 and 2 select original Louvain and Louvain with multilevel refinement. [Full controls](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/blob/v0.3.1.9005-beta.5/SUNLouvainPath/README.md#english)

## The graph used for Leiden

On the bundled ten-cell SNN, the example returns seven distinct final partitions over all nonnegative resolutions. The query at `1/2` returns two groups and the query at `4/5` returns three. Use `obj <- VerifyLouvainExample("ten_cells")` to construct this example object. [Query results](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/blob/v0.3.1.9005-beta.5/validation/beta5/leiden-ten-cells.tsv)

The default Seurat 5.5 call to leidenbase represents each positive SNN matrix entry by one directed unit arc, including diagonal self-loops. Leiden optimizes on this support graph. Singleton handling and classical modularity scoring use the original weighted, off-diagonal SNN. A fixed seed controls visit ordering, and seeds below one map to one. The optimizer runs `n.iter` outer iterations. The alternative igraph backend and the CPM objective have separate semantics.

## The formal result and the implementation

Fix the finite graph, initial grouping, visit and tie rules, initial random state and iteration count of the formal Leiden model. For every raw partition `P`, **`P` belongs to the enumeration if and only if the model returns `P` at some nonnegative real resolution**. The quality differences used to choose moves are affine in resolution. The proof handles the strict local-move threshold, ties in constrained refinement, graph contraction, exact boundary points and the open intervals to their right. [Lean sources and standalone build instructions](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/tree/v0.3.1.9005-beta.5/lean/Leiden)

Lean verifies the exact mathematical model. Independent tests compare the R/C++ implementation against the upstream optimizer's control flow with rational fixed-resolution scoring. MML extends the native positive domain to resolution zero. For two cells joined by one edge without self-loops, the merge gain is `2 − r`. At exactly `2 − 10/2^52` the cells remain separate, and immediately to the left they merge. [Endpoint regression test](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/blob/v0.3.1.9005-beta.5/SUNLouvainPath/tests/leiden-path.R)

For a fixed number of outer iterations, Lean gives an upper bound of `O(n^21)` on the candidate-score entries examined by the formal scan for `n` cells. This is a worst-case operation count for that model. [Exact cost inequality](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/blob/v0.3.1.9005-beta.5/lean/Leiden/LeidenCost.lean)

The released Windows binary matched the independent exact reference, including raw group IDs, at **2,402 of 2,402** probes on 26 graph and parameter configurations. Native double-precision Leiden returned 2,345 results, with eight differences in cell membership. Four were explained by conversion of the input resolution to binary64. Four remained after using the same binary64 input in the exact reference. The native wrapper also rejected 31 single-cell queries, for which MML returned the unique partition. [Validation and reproduction records](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/blob/v0.3.1.9005-beta.5/validation/beta5/leiden-verification.md)

Junbo Wang and Jianyou Liao developed MML with assistance from GPT-6.2 Astra. Both authors take joint responsibility for the reported results. The manuscript is in preparation. Please contact the authors before citing. [Junbo Wang](mailto:1124315977@qq.com) · [Jianyou Liao](mailto:liaojy3@mail.sysu.edu.cn)

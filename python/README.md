# MML Beta 10 for Python

[English](README.md) · [简体中文](README.zh-CN.md)

MML enumerates the distinct partitions a fixed Louvain or Leiden optimizer can return as resolution varies. Each partition comes with its exact resolution intervals and classical modularity. You can apply your own evaluation metric to the membership table. This Python distribution uses the Beta 10 C++17 kernels directly and runs independently of R. [Release and downloads](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/tag/v0.3.1.9010-beta.10)

## Installation

Use Python 3.10 or later. Download the wheel for your platform, then run one of the following commands in the download directory.

~~~sh
# Windows x64
python -m pip install mml_clustering-0.3.1b10-py3-none-win_amd64.whl
# Linux x86-64, glibc 2.28 or later
python -m pip install mml_clustering-0.3.1b10-py3-none-manylinux_2_28_x86_64.whl
~~~

NumPy, SciPy and pandas are installed as dependencies. To work with H5AD files, also install AnnData with `python -m pip install anndata`. For a source build, install a C++17 compiler and Boost headers including JSON and Multiprecision (Boost 1.75 or later), then run `python -m pip install mml_clustering-0.3.1b10.tar.gz`. Set `CXX` or `BOOST_INCLUDEDIR` to select a compiler or header directory. The native worker runs on the local machine and uses a private temporary directory for numeric arrays.

## Run an example

~~~python
from mml_clustering import verify_example

ten = verify_example("ten_cells")     # 10 cells, 12 partitions, 12 intervals
hesc = verify_example("hesc")         # 498 cells, 975 partitions, 992 intervals
print(hesc.recommendation.to_string(index=False))
~~~

Both examples enumerate every cluster count and verify cell memberships, exact boundaries, scores and recommendations against the R reference. The ordinary default of 101 clusters retains 303 HESC partitions. [Validation](validation/README.md)

## Analyze a fixed SNN

~~~python
import math
import anndata as ad
from mml_clustering import enumerate_louvain

adata = ad.read_h5ad("cells.h5ad")
r = enumerate_louvain(adata, graph="RNA_snn", k=20, workers=4,
                      r_max=math.inf, max_clusters=math.inf)
print(r.scores.loc[r.scores["is_max"]])
r.store(adata)                         # tables in adata.uns["mml"]
adata.write_h5ad("cells_with_mml.h5ad")
~~~

Supply the SNN already stored in `adata.obsp` and the actual construction neighbour count when known. The same call accepts a symmetric SciPy sparse matrix or a dense array with optional `cell_names=`. The matrix order is the visit order. Scanpy's `connectivities` can represent a different graph construction; specify the matrix you intend to analyze.

- `weights="auto"` projects nonzero off-diagonal weights onto one bounded Jaccard table and reports the table selection and observed error in `r.settings["auto_weights"]`. The projected graph is `r.auto_graph`. Use `weights="jaccard"` for strict matching and `weights="stored"` with omitted `k` for exact binary64 weights.
- `r_max` defaults to positive infinity and `max_clusters` defaults to 101. `max_clusters=math.inf` retains all counts. The default resolution split points are 0.5, 1 and 2. Set `workers=1` for serial execution. Fraction strings such as `"1/3"` keep exact input values.
- `r.partitions` contains one row per cell and one column per partition. `r.intervals` gives the exact bounds and their inclusion flags, including single-point intervals. `r.scores` contains exact and numeric classical modularity and all maximum flags. `r.recommendation` distinguishes an attained first resolution from an open infimum with a representative resolution.
- `r.store(adata)` stores the tables, projected graph where applicable, and JSON-encoded settings. Read the settings after an H5AD round trip with `json.loads(adata.uns["mml"]["settings_json"])`. Original graph weights and cell labels stay available.

## Select the optimizer

~~~python
r = enumerate_louvain(
    adata, graph="RNA_snn", k=20, louvain_engine="seurat",
    seurat_control={"algorithm": 4, "n_iter": 3, "random_seed": 1,
                    "resolution": ["1/2", "4/5"]},
)
print(r.queries)
~~~

The default Simple engine follows Beta 10's deterministic Louvain rules. The Seurat engine implements the exact-arithmetic Beta 10 paths for Louvain (1), multilevel-refinement Louvain (2) and Leiden RBConfiguration (4). `r.raw` holds optimizer memberships before singleton postprocessing. `r.query_idents` provides the queried memberships. Louvain supports `n_start`, `n_iter`, `random_seed`, `group_singletons` and `modularity_fxn`; objective 2 has an upper resolution of 1. Leiden interprets positive entries as directed unit arcs, accepts `initial_membership` (one-based) and `node_sizes`, and scores classical modularity on the weighted off-diagonal SNN. Seurat's dotted control names are also accepted.

The existing Lean theorem on the projected graph covers the deterministic Simple reference algorithm, including complete coverage and a polynomial arithmetic-operation bound. The Python binding and packaged executables are checked against the frozen R outputs. [Formal proofs](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/download/v0.3.1.9010-beta.10/MML_Beta10_Lean.zip)

Developers: Junbo Wang, Guobin Li and Jianyou Liao. GPT assisted with development. The authors take responsibility for the released work. Distributed under GPL-3.0. [License](COPYING)

# MML

**Explore every clustering across resolutions without choosing a grid.**

[Project homepage](https://bioinfocentersysmh.github.io/Modularity-Max-Cluster-Under-Louvain/) · [bioRxiv preprint](https://doi.org/10.64898/2026.12.13.773765)

**English** · [简体中文](README.zh-CN.md)　|　[Start with R](docs/examples/r.md) · [Start with Python](docs/examples/python.md) · [Proofs and runtime](#proofs-and-runtime) · [Downloads](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/latest)

**Check your installation.** Install MML and its dependencies in [R](docs/examples/r.md#install) or [Python](docs/examples/python.md#install). Run the [built-in check](https://bioinfocentersysmh.github.io/Modularity-Max-Cluster-Under-Louvain/#code) in that language. Expect **975 clusterings and 992 intervals**. The check works offline without Scanpy or the full Seurat package.

**Reproduce the figures.** Follow the [R instructions](docs/examples/r.md#run) for Seurat or the [Python instructions](docs/examples/python.md#run) for Scanpy. Each script saves `mml-P6.png` and `mml-P8.png` and counts the 20 cells that change groups.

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

On a Jaccard SNN graph with a fixed neighbor count, **MML can enumerate every distinct Simple Louvain result across all nonnegative resolutions in polynomial time** under the [conditions below](#proofs-and-runtime). On this graph, the default cap of 101 clusters retains 303 solutions. The built-in check and both tutorials remove the cap to find all 975.

Choose a score that reflects your question. MML computes **classical modularity** for each candidate. You can also use the memberships to calculate silhouette width or the Dunn index in a chosen embedding, apply CDI to expression counts, or score how well a set of markers separates the groups. Check the preferred direction of each score and inspect the leading candidates.

In the 498-cell example, classical modularity (Q) favors **P6, with 8 clusters**. Its adjusted Rand index (ARI) against the nine reference classes is 0.93096. Ranking by ARI gives **P8, with 9 clusters** and an ARI of 0.97390. [Compare the scores and cell assignments](docs/hesc/methods.md)

| P6 · 8 clusters | P8 · 9 clusters |
| --- | --- |
| ![P6 shows 83 cells in blue in cluster 7](docs/hesc/seurat-p6.png) | ![P8 assigns 20 of these cells to the orange cluster 9](docs/hesc/seurat-p8.png) |

**UMAP of the same 498 cells.** Each dot represents a cell. The axes give its two UMAP coordinates and color indicates its cluster. Look at the upper left. Of the 83 cells in cluster 7 in P6, 63 stay blue and 20 form the orange cluster 9 in P8. All other clusters keep their members.

<a id="r"></a>
<a id="python"></a>

## Try it on the same 498 cells

Choose one language. Run its script in a fresh folder with internet access for the example data. The scripts select P6 by Q and use P8 from the [published ARI scores](docs/hesc/methods.md). They count the changes directly from the cell labels.

| Environment | From data to plot | Choose a metric | Full script |
| --- | --- | --- | --- |
| R · Seurat | [R tutorial](docs/examples/r.md) | [clusterCrit and silhouette](docs/examples/r.md#geometry) | [R script](docs/examples/first-run.R) |
| Python · Scanpy | [Python tutorial](docs/examples/python.md) | [scikit-learn](docs/examples/python.md#geometry) | [Python script](docs/examples/first-run.py) |

Both tutorials also cover search limits, Seurat Louvain and Leiden, and how to use your own data.

The [Digits and UCI HAR study](docs/cross-domain/README.md) compares uniform and adaptive resolution sampling with exhaustive enumeration on handwritten digit images and smartphone sensor data.

## Proofs and runtime

**How can a finite search cover a continuous range?** When a cell compares two groups, each score is a straight line in the resolution. The preferred group can change where the lines cross. MML checks the crossing itself and the ranges on either side. For the 498 cells above, the five-cluster solution P3 occurs only from about 0.01076 to 0.01486. A grid with step 0.05 skips the entire interval. [Check the boundaries](docs/grid.md)

[Gupta and Roughgarden’s work on single-parameter greedy algorithms](https://doi.org/10.1137/15M1050276) inspired us to track where scores cross. For Louvain, we prove that both the number of possible crossings and the work between them grow at most polynomially with the number of cells. [How the proof builds on earlier work](docs/MATHEMATICAL_PROOF.md#related-work)

The proof assumes a Jaccard SNN graph with a fixed neighbor count and positive total edge weight. Fix the rules for ordering visits, moving cells and breaking ties. For Seurat Louvain, also fix the random seed, number of starts and iteration limit. In Seurat Louvain mode, the default modularity function covers $0 \le r < \infty$. Its second modularity function restricts the search to $[0,1]$.

[Simple Louvain proof](docs/MATHEMATICAL_PROOF.md) · [Seurat Louvain proof](docs/seurat/POLYNOMIAL.md) · [Lean proofs and Leiden model](proofs/README.md)

![MML runtime for 1,000 to 40,000 fibroblasts under four search settings](docs/benchmarks/runtime.en.png)

**How much time do the limits save?** On 40,000 cells, the full search averaged **5 h 40 min**. Keeping at most 101 clusters reduced the mean to **1 h 6 min**. Searching only through resolution 1 took **2 min 31 s** and excluded all results found only above 1.

MML Simple Louvain ran with eight workers on five SNN graphs per size from the [fibroblast atlas](https://doi.org/10.1038/s41586-021-03549-5). Times start after graph loading. Points show means and bars show one standard deviation. Both axes are logarithmic. [Measurements and settings](docs/benchmarks/README.md)

## References

- Classical modularity · [Newman & Girvan (2004)](https://doi.org/10.1103/PhysRevE.69.026113)
- Resolution parameter · [Reichardt & Bornholdt (2006)](https://doi.org/10.1103/PhysRevE.74.016110)
- Louvain · [Blondel et al. (2008)](https://doi.org/10.1088/1742-5468/2008/10/P10008)
- Single-parameter greedy algorithms · [Gupta & Roughgarden (2017)](https://doi.org/10.1137/15M1050276)
- Leiden · [Traag et al. (2019)](https://doi.org/10.1038/s41598-019-41695-z)

## Authors

[Junbo Wang](mailto:1124315977@qq.com) · [Guobin Li](mailto:434471183@qq.com) · [Yuepeng Ding](https://github.com/Dofta) · [Jianyou Liao](mailto:liaojy3@mail.sysu.edu.cn)

## Contributors

- Junbo Wang, Guobin Li, and Jianyou Liao developed MML and take joint responsibility for the reported results.
- Yuepeng Ding ([@Dofta](https://github.com/Dofta)) contributed the protocol, analysis code, and [results report](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/blob/2be95096b9f7df3f5ee70e468c0753d0891918b0/experiments/cross_domain/v2/README.md) for the [cross-domain experiments on Digits and UCI HAR](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/tree/experiments/cross-domain-digits-har).

## Citation

You can cite the [MML preprint](https://doi.org/10.64898/2026.12.13.773765) using this BibTeX entry.

```bibtex
@article{wang2026mml,
  author  = {Junbo Wang and Guobin Li and Yuepeng Ding and Junrong Chen and
             Gen Li and Suijun Chen and Junbo Zeng and Jianyou Liao and
             Yiqing Zheng and Maojin Liang},
  title   = {Polynomial-time enumeration of {Louvain} clusterings across all
             resolution values in single-cell {RNA} sequencing},
  journal = {bioRxiv},
  year    = {2026},
  month   = dec,
  note    = {Preprint},
  doi     = {10.64898/2026.12.13.773765},
  url     = {https://doi.org/10.64898/2026.12.13.773765}
}
```

[bioRxiv v1](https://www.biorxiv.org/content/10.64898/2026.12.13.773765v1), posted December 15, 2026. Code versions cited in v1: [R package and Lean proofs (v0.3.1.9080)](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/tree/v0.3.1.9080) · [Supplementary Fig. 7 code](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/tree/fd5785f388fa3a618cfd72321fe0d2d4fdeb34e2/experiments/cross_domain/v2).

We added the Seurat Louvain proofs after releasing v0.3.1.9080. The [Lean proof index](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/blob/14a8d0323450c7f4f1d94d7f861148467f0e3a9f/proofs/README.md) covers Simple Louvain, Seurat Louvain and Leiden.

[Get help](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/issues) · [Repository license](LICENSE) · [R license](MML/inst/COPYING) · [Python license](python/COPYING)

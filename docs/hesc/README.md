# One dataset for Seurat and Scanpy

[R tutorial](../examples/r.md) · [Python tutorial](../examples/python.md) · [R 中文教程](../examples/r.zh-CN.md) · [Python 中文教程](../examples/python.zh-CN.md)

Both files contain the same 498 cells in the same order from the human embryonic stem cell differentiation study [GSE85066](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE85066). Each tutorial downloads only the file it needs.

两份文件收录的是同一批 498 个细胞，排列顺序也一样。数据来自一项人胚胎干细胞分化研究。选你熟悉的语言，跟着对应的教程做，代码会自动下载所需的文件。

| Purpose · 用途 | [Seurat](https://raw.githubusercontent.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/9b553c25c2057c2d5b9ffee9b991c1ead2575253/docs/hesc/hesc.rds) | [AnnData](https://raw.githubusercontent.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/9b553c25c2057c2d5b9ffee9b991c1ead2575253/docs/hesc/hesc.h5ad) |
| --- | --- | --- |
| Cluster on the 20-neighbor Jaccard SNN · 分群 | `hesc[["RNA_snn"]]` | `adata.obsp["RNA_snn"]` |
| Score on the ten original principal components · 计算几何指标 | `Embeddings(hesc, "pca")` | `adata.obsm["X_pca"]` |
| Plot the same two coordinates · 展示分群 | `Embeddings(hesc, "umap")` | `adata.obsm["X_umap"]` |

The SNN matches MML's built-in HESC graph. The [ten principal components](hesc-pca.csv) were used to build that graph. UMAP was computed separately from 30 principal components. Keep the supplied graph and coordinates for this example. To keep downloads small, the expression matrix includes only 100 variable features from [SUN's public example](https://github.com/BioinfoCenterSYSMH/SUN-Project/blob/fce0623bb02f3e6292a9421c0af23acfc6a0abc7/data/hesc_demo.rda) ([MIT license](SUN-LICENSE.txt)). Use the original expression data for a full analysis.

这里的 SNN 图和 MML 自带的 HESC 示例图一样。建图用的是前 10 个主成分，UMAP 坐标则是用 30 个主成分单独算出来的。为了让文件小一些，表达矩阵里只保留了 SUN 公开示例中的 100 个高变特征。跟着教程做时，直接用文件里现成的图和坐标就行。如果要做完整的表达分析，请用原始表达数据。

<a id="checksums"></a>

## Tutorial data and checksums · 教学数据与校验值

Both tutorials use [the same dataset snapshot](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/tree/9b553c25c2057c2d5b9ffee9b991c1ead2575253/docs/hesc) with MML 0.3.1.9080 for R and `mml-clustering` 0.3.1b13 for Python. Each script checks its file against the corresponding [SHA-256 checksum](SHA256SUMS) before loading it. If the check fails, rerun step 1 in an empty folder.

两份教程用的是同一版数据。R 版用 MML 0.3.1.9080，Python 版用 `mml-clustering` 0.3.1b13。每次读入数据前，脚本都会自动核对文件的 [SHA-256 校验值](SHA256SUMS)。如果校验没通过，请换到一个空文件夹里，重新运行第 1 步。

## Reproduce the figures · 复现教程图

Run [plot.R](plot.R) or [plot.py](plot.py) in this folder after installing the tutorial packages. The R export also uses `ggplot2`, `ragg` and `svglite`. Both scripts use Arial and the same ColorBrewer Paired colors. The overview shows the Seurat panels. Each tutorial shows its own plotting library's output.

想画出和教程里一样的图，先装好教程用到的包，再到这个文件夹里运行相应的绘图脚本。用 R 导出图片还需要 `ggplot2`、`ragg` 和 `svglite`。两套图都用 Arial 字体和同一套 Paired 配色。首页和 R 教程里的图用 Seurat 绘制，Python 教程里的图用 Scanpy 绘制。

[Compare scores](methods.md) · [比较评分](methods.zh-CN.md) · [P6 and P8 memberships](winning-memberships.csv)

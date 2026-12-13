"""Reproduce the Scanpy panels from docs/hesc. 在 docs/hesc 目录中重绘 Scanpy 图。"""
import matplotlib.pyplot as plt
import numpy as np
import scanpy as sc
from matplotlib.colors import to_rgba
from mml_clustering import enumerate_louvain

adata = sc.read_h5ad("hesc.h5ad")  # AnnData object / AnnData 对象
fit = enumerate_louvain(  # MMLResult object / MMLResult 结果对象
    adata, graph="RNA_snn", k=20, weights="jaccard",
    r_max=float("inf"), max_clusters=float("inf"),
)
# fit.partitions is a pandas DataFrame with one row per cell. 每行一个细胞的数据框。
colors = ["#33A02C", "#6A3D9A", "#A6CEE3", "#E31A1C", "#B2DF8A",
          "#FB9A99", "#1F78B4", "#B15928", "#FF7F00"]  # Paired
titles = {"P6": "P6 groups 498 cells into eight clusters",
          "P8": "P8 splits cluster 7 into two groups"}
plt.rcParams.update({"font.family": "Arial", "pdf.fonttype": 42, "svg.fonttype": "none",
                     "axes.linewidth": 0.62, "axes.labelsize": 7, "font.size": 6,
                     "xtick.labelsize": 6, "ytick.labelsize": 6,
                     "xtick.major.width": 0.62, "ytick.major.width": 0.62})
for chosen, title in titles.items():
    # pandas Series indexed by cell name / 按细胞名索引的一列群号
    labels = fit.partitions[chosen]
    adata.obs["mml_group"] = labels.reindex(adata.obs_names).astype("category")
    assert len(labels) == 498 and not adata.obs["mml_group"].isna().any()
    fig, ax = plt.subplots(figsize=(89/25.4, 73/25.4))  # Figure, Axes / 画布和坐标区
    fig.subplots_adjust(left=0.119, right=0.85, top=0.897, bottom=0.145)
    sc.pl.umap(adata, color="mml_group", palette=colors, size=14, linewidth=0,
               ax=ax, show=False, legend_loc=None, title=title)
    ax.set_title(title, size=7, weight="bold", loc="center", pad=5)
    ax.set(xlim=(-12.5, 16.5), ylim=(-12, 12), xlabel="UMAP 1", ylabel="UMAP 2",
           xticks=range(-10, 16, 5), yticks=range(-10, 11, 5))
    ax.set_aspect("equal")
    ax.yaxis.labelpad = 1.5
    ax.tick_params(pad=2.5, length=2.85)
    ax.spines[["top", "right"]].set_visible(False)
    groups = adata.obs["mml_group"].cat.categories
    keys = [plt.Line2D([], [], ls="", marker="o", ms=5, mew=0,
                      color=colors[i-1], label=str(i)) for i in groups]
    ax.legend(handles=keys, title="Cluster", loc="center left", bbox_to_anchor=(1.015, 0.5),
              frameon=False, handlelength=1, handletextpad=0.6, labelspacing=1,
              fontsize=6, title_fontsize=7)
    dots = ax.collections[0]
    assert len(dots.get_offsets()) == 498
    assert np.allclose(dots.get_offsets(), adata.obsm["X_umap"])
    assert np.allclose(dots.get_facecolors(), [to_rgba(colors[i-1]) for i in labels])
    stem = "scanpy-" + chosen.lower()
    for dpi in (300, 600):
        fig.savefig(f"{stem}-{dpi}.png", dpi=dpi)
        fig.savefig(f"{stem}-{dpi}.tiff", dpi=dpi, pil_kwargs={"compression": "tiff_lzw"})
    fig.savefig(stem + ".pdf")
    fig.savefig(stem + ".svg")
    plt.close(fig)
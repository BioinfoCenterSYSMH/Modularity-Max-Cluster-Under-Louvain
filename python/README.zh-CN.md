# MML Beta 10 Python 版

[English](README.md) · [简体中文](README.zh-CN.md)

给定一张细胞 SNN 图，MML 枚举指定 Louvain 或 Leiden 算法在不同分辨率下可以返回的分群，保留只在某一个端点出现的方案。每种划分都附带精确分辨率区间和经典模块度。研究者也可以在同一批分群上计算其他评价指标。Python 版直接使用 Beta 10 的 C++17 计算核心，运行时独立于 R。[发行页与下载](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/tag/v0.3.1.9010-beta.10)

## 安装

需要 Python 3.10 或更新版本。下载适合操作系统的 wheel，在下载目录执行相应命令。

~~~sh
# Windows x64
python -m pip install mml_clustering-0.3.1b10-py3-none-win_amd64.whl
# Linux x86-64，glibc 2.28 或更新版本
python -m pip install mml_clustering-0.3.1b10-py3-none-manylinux_2_28_x86_64.whl
~~~

pip 会安装 NumPy、SciPy 和 pandas。读写 H5AD 文件时再运行 `python -m pip install anndata`。从源码安装需先准备 C++17 编译器和 Boost 头文件（1.75 或以上，含 JSON 和 Multiprecision），然后执行 `python -m pip install mml_clustering-0.3.1b10.tar.gz`。`CXX`、`BOOST_INCLUDEDIR` 可指定编译器和头文件目录。计算在本机进行，数值数组通过每次调用独立的临时目录传输。

## 验证示例

~~~python
from mml_clustering import verify_example

ten = verify_example("ten_cells")    # 10 个细胞，12 种划分，12 段区间
hesc = verify_example("hesc")        # 498 个细胞，975 种划分，992 段区间
print(hesc.recommendation.to_string(index=False))
~~~

两个示例都会枚举全部群数，逐项核对细胞归属、端点、评分和推荐。日常调用的默认群数上限为 101，HESC 在此设置下保留 303 种划分。[验证记录](validation/README.md)

## 分析自己的 SNN

~~~python
import math
import anndata as ad
from mml_clustering import enumerate_louvain

adata = ad.read_h5ad("cells.h5ad")
r = enumerate_louvain(adata, graph="RNA_snn", k=20, workers=4,
                      r_max=math.inf, max_clusters=math.inf)
print(r.scores.loc[r.scores["is_max"]])
r.store(adata)
adata.write_h5ad("cells_with_mml.h5ad")
~~~

把 `graph` 换成 `adata.obsp` 中实际存放 SNN 的键，已知建图近邻数时将 `k` 设为对应数值。也可以直接传入对称的 SciPy 稀疏矩阵或二维数组，用 `cell_names=` 指定细胞名；行顺序决定访问顺序。Scanpy 的 `connectivities` 可以来自其他建图方式，应按分析目标选取矩阵。

- 默认的 `weights="auto"` 将非对角正边映射到有界的 Jaccard 表，`r.settings["auto_weights"]` 给出选表方式和实际误差，`r.auto_graph` 保存转换图。`weights="jaccard"` 严格核对表值；`weights="stored"` 并省略 `k` 时按存储的双精度权重精确枚举。
- `r_max` 默认为正无穷，`max_clusters` 默认为 101。设为 `max_clusters=math.inf` 即保留所有群数。默认并行分割点为 0.5、1、2，单线程可设置 `workers=1`。输入 `"1/3"` 这类分数字符串可保留分辨率的精确值。
- `r.partitions` 的每一行是一个细胞，每个分群方案占一列；`r.intervals` 给出精确端点和开闭。`r.scores` 给出经典模块度精确值、近似值及全部并列最高分标记；`r.recommendation` 区分可取到的最小分辨率和只有下确界时的代表分辨率。
- `r.store(adata)` 将结果表、适用时的转换图和 JSON 编码的设置写入 `adata.uns["mml"]`。保存并重读 H5AD 后，可用 `json.loads(adata.uns["mml"]["settings_json"])` 取回设置，原图和细胞标签继续保留。

## 选择分群算法

~~~python
r = enumerate_louvain(
    adata, graph="RNA_snn", k=20, louvain_engine="seurat",
    seurat_control={"algorithm": 4, "n_iter": 3, "random_seed": 1,
                    "resolution": ["1/2", "4/5"]},
)
print(r.queries)
~~~

默认 Simple 引擎使用 Beta 10 的确定性 Louvain 规则。Seurat 模式的算法 1、2、4 分别对应 Louvain、多层细化 Louvain、Leiden RBConfiguration 的精确算术路径。`r.raw` 提供单例处理前的分群，`r.query_idents` 提供所查询分辨率的细胞归属。Louvain 可设置 `n_start`、`n_iter`、`random_seed`、`group_singletons`、`modularity_fxn`；目标函数 2 的分辨率上限为 1。Leiden 使用正边支持上的有向单位弧，可设置 `initial_membership`（从 1 编号）与 `node_sizes`，经典模块度按加权非对角 SNN 计算。Seurat 原有的带点参数名也可使用。

已有 Lean 证明覆盖投影图上确定性 Simple 参考算法的无遗漏枚举和多项式算术操作上界。Python 接口和发行包另通过与冻结 R 结果逐项比较验收。[Lean 证明](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/releases/download/v0.3.1.9010-beta.10/MML_Beta10_Lean.zip)

开发者为王俊博、李国斌、廖建友。GPT 辅助开发，作者对发布成果负责。[GPL-3.0 许可证](COPYING)

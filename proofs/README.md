# MML proofs · Lean 形式证明

[Simple Louvain](#simple-louvain) · [Seurat Louvain](#seurat-louvain) · [Leiden](#leiden)

This directory covers the Simple Louvain and Leiden reference models, the Jaccard projection theorems and the integer score bounds used by Simple to keep a node in its current group across a whole resolution interval. Regression tests cover adaptive initial cuts and parallel branch scheduling. The commands below use Lean 4.19.0, Python 3, a POSIX shell and the project-specific mathlib dependencies. Start each block in the directory containing `proofs/` and `lean/`.

本目录收录 Simple Louvain 与 Leiden 参考模型、Jaccard 投影定理，以及 Simple 判断节点可在整段分辨率内留在原群的整数得分界。通过回归测试核验初始切点选择和动态分支调度。以下命令使用 Lean 4.19.0、Python 3、POSIX shell 和各工程所需的 mathlib 依赖。请从包含 `proofs/` 和 `lean/` 的目录开始运行。

[Simple Louvain](../lean/README.md) · [Seurat Louvain](../docs/seurat/POLYNOMIAL.md) · [Seurat Louvain 中文证明](../docs/seurat/POLYNOMIAL.zh-CN.md) · [Leiden](leiden/README.md)

## Rational-weight stay certificates · 有理数边权的留群条件

`RationalStay.lean` proves a bound for two disjoint candidate groups, the singleton and multicell stay conditions, and interpolation of affine score inequalities across an interval. This module imports Lean's standard library. Run the following command with Lean 4.19.0. [Source](RationalStay.lean) · [Recorded compiler check](rational-stay-lean.log)

`RationalStay.lean` 证明互不重叠的两个候选群之间的得分界、单细胞群与多细胞群的留群条件，以及线性得分不等式在整段区间内成立的条件。该模块使用 Lean 标准库。使用 Lean 4.19.0 执行以下命令。

```sh
lean -DwarningAsError=true proofs/RationalStay.lean
```

## Simple Louvain

**Theorem 1 · Exact resolution sets.** For a partition $P$, let $R(P)$ be the union of the [table rows](../lean/SimpleIntervals.lean#L32) labelled $P$. This set can include disjoint intervals and isolated points. For every $r \ge 0$, [`simpleResolutionExact`](../lean/SimpleIntervals.lean#L50) proves that $r \in R(P)$ if and only if a direct run on the original Jaccard weights returns $P$. [Exactly one output covers each nonnegative resolution](../lean/SimpleIntervals.lean#L79). For fixed $k$, [`simpleCountsBound`](../lean/SimpleIntervals.lean#L114) bounds both the number of distinct partitions and the total number of interval and point records by $O_k(n^6)$.

**定理 1 · 每种分群对应哪些分辨率？** 在[区间表](../lean/SimpleIntervals.lean#L32)中找出标为 $P$ 的所有行，把它们表示的范围取并集，就得到 $R(P)$。同一种分群可以出现在几个互不相连的区间里，也可能只在某个点出现。[集合相等的证明](../lean/SimpleIntervals.lean#L67)说明，对任意非负分辨率 $r$，$r \in R(P)$ 当且仅当用原始 Jaccard 权重在 $r$ 处单独运行 Simple Louvain 得到 $P$。每个非负分辨率都[恰好对应一种分群](../lean/SimpleIntervals.lean#L79)。固定近邻数 $k$ 后，不同分群的数量和区间、单点的记录总数[均为 $O_k(n^6)$](../lean/SimpleIntervals.lean#L114)。

Build the original project and run its two-cell scoring example. The project pins its own Lean and mathlib versions. 在独立目录编译原始工程，并运行两个细胞的评分示例。

```sh
(cd lean && lake update && lake exe cache get && lake build && lake env lean --run ScoredExample.lean)
(cd lean && lake env lean -DwarningAsError=true SimpleIntervals.lean)
```

The projection checker takes two arguments, the Lean executable and a standalone mathlib checkout with its compiled library and dependencies. It rebuilds the 22 required reference modules in a fresh temporary directory. `upper_scores_exact` establishes full coverage and exact classical scores on a bounded Jaccard-encoded graph. `upper_arithmetic_n14` bounds arithmetic operations in the deterministic reference algorithm by `C(K)n^14` for fixed dictionary cap `K` and `n > 0`. [Encoded graph](AutoProjection.lean) · [Projection theorem](ProjectionDomain.lean)

投影验证脚本接收两个参数，即 Lean 可执行文件和已编译的独立 mathlib 工程目录。脚本在新临时目录中编译所需的 22 个模块。`upper_scores_exact` 证明编码图上的全部可达划分及其经典模块度都得到覆盖。固定字典上限 `K` 时，`upper_arithmetic_n14` 给出确定性参考算法 `C(K)n^14` 次算术操作的上界，适用于 `n > 0`。

```sh
git clone --depth 1 --branch v4.19.0 https://github.com/leanprover-community/mathlib4.git mathlib4
(cd mathlib4 && lake exe cache get)
python proofs/check_projection_proof.py "$(cd mathlib4 && elan which lean)" mathlib4
```

## Seurat Louvain

Fix the graph, seed, ordering and tie rules, number of starts and iteration limit. For each resolution in the specified domain, exactly one row of the interval table gives the result of running the exact reference model at that resolution. This includes partitions that appear at a single resolution. Both Louvain algorithms support both objectives. The weighted-degree objective covers all nonnegative resolutions. The unit-mass objective covers $[0,1]$.

固定图、随机种子、访问顺序、平分时的取舍规则、启动次数和迭代上限后，在允许的范围内任取一个分辨率，都能在区间表中找到唯一对应的一行。按同样的规则在这个分辨率上单独运行一次，得到的分群与表中一致。哪怕某种分群只在一个分辨率上出现，表里也有它的位置。

两种 Louvain 算法都可以选用两种目标函数。以加权度为细胞质量时，分辨率可以取任意非负实数。每个细胞的质量都取 1 时，分辨率范围为 $[0,1]$。

| What to check · 要核对的问题 | Lean source · 证明入口 |
| --- | --- |
| Which row matches a resolution? · 给定分辨率，该看哪一行？ | [`degree_path` and `unit_path`](../lean/SeuratComplete.lean#L92) |
| When does a run stop, and which start wins? · 何时停止迭代？多次启动后选哪一次？ | [`exact_table_execution`](../lean/SeuratOperational.lean#L174) |
| How are singletons assigned? · 只含一个细胞的群怎样依次归并？ | [Singletons](../lean/SeuratSingleton.lean) · [Cluster limit and score · 群数上限与评分](../lean/SeuratComplete.lean#L69) |
| Which distinct partitions tie for the best classical modularity? · 去重后，哪些分群的经典模块度并列最高？ | [`kept_iff` and `optima_iff`](../lean/SeuratSelection.lean#L61) |
| How many candidate scores are inspected? · 需要检查多少个候选得分？ | [Both objectives · 两种目标函数](../lean/SeuratComplete.lean#L92) · [Sparse graphs · 稀疏图](../lean/SeuratSparse.lean#L27) |

[Assumptions and bounds](../lean/README.md#seurat-louvain-with-exact-arithmetic) · [Mathematical proof](../docs/seurat/POLYNOMIAL.md) · [中文数学证明](../docs/seurat/POLYNOMIAL.zh-CN.md)

Build the Louvain project once, as shown above. To check the 39 axiom reports and run both Seurat examples, use the commands below. 按上面的步骤编译好 Louvain 工程后，运行以下命令就能查看 39 条定理所依赖的公理，并核对两组 Seurat 示例。

```sh
(cd lean && lake env lean -DwarningAsError=true SeuratAudit.lean)
(cd lean && lake env lean -DwarningAsError=true --run SeuratExample.lean)
(cd lean && lake env lean -DwarningAsError=true --run SeuratDemo.lean)
```

## Leiden

Build the RBConfiguration reference model and run the six checks of principal moves, exact boundaries and refinement decisions. The completeness theorem covers the model with fixed input, ordering rules and outer iteration count. For a fixed iteration count its cost bound is `O(n^21)` candidate-score entries. The [Leiden guide](leiden/README.md) gives the precise operational and arithmetic assumptions. [Leiden sources and archived compile log](leiden/)

编译 RBConfiguration 参考模型，运行主移动、端点及细化规则的六项检查。模型的完备性定理固定输入、访问顺序规则和外层迭代次数。外层迭代次数固定时，其上界为 `O(n^21)` 个候选评分条目。[Leiden 指南](leiden/README.md) 给出了操作规则及算术模型的详细前提。

```sh
(cd proofs/leiden && lake update && lake exe cache get && lake build && lake env lean -DwarningAsError=true --run LeidenExample.lean)
```

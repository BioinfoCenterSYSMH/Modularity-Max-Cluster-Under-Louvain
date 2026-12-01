# MML Beta 13 Lean proofs · Lean 形式证明

The archive includes the Simple Louvain and Leiden reference models, the Jaccard projection theorems and the integer score bounds used by Simple to keep a node in its current group across a whole resolution interval. Beta 13 uses regression tests to verify adaptive initial cuts and parallel branch scheduling. The commands below use Lean 4.19.0, Python 3, a POSIX shell and the project-specific mathlib dependencies. Start each block in the directory containing `proofs/` and `validation/`.

证明包包括 Simple Louvain 与 Leiden 参考模型、Jaccard 投影定理，以及 Simple 判断节点可在整段分辨率内留在原群的整数得分界。Beta 13 通过回归测试核验初始切点选择和动态分支调度。以下命令使用 Lean 4.19.0、Python 3、POSIX shell 和各工程所需的 mathlib 依赖。请从包含 `proofs/` 和 `validation/` 的目录开始运行。

## Rational-weight stay certificates · 有理数边权的留群条件

`RationalStay.lean` proves a bound for two disjoint candidate groups, the singleton and multicell stay conditions, and interpolation of affine score inequalities across an interval. This module imports Lean's standard library. Run the following command with Lean 4.19.0. [Source](RationalStay.lean) · [Recorded compiler check](../validation/rational-stay-lean.log)

`RationalStay.lean` 证明互不重叠的两个候选群之间的得分界、单细胞群与多细胞群的留群条件，以及线性得分不等式在整段区间内成立的条件。该模块使用 Lean 标准库。使用 Lean 4.19.0 执行以下命令。

```sh
lean -DwarningAsError=true proofs/RationalStay.lean
```

## Simple Louvain

Build the original project and run its two-cell scoring example. The project pins its own Lean and mathlib versions. 在独立目录编译原始工程，并运行两个细胞的评分示例。

```sh
python -m zipfile -e proofs/Louvain_Lean_proof.zip build-simple
(cd build-simple/lean && lake update && lake exe cache get && lake build && lake env lean --run ScoredExample.lean)
```

The projection checker takes two arguments, the Lean executable and a standalone mathlib checkout with its compiled library and dependencies. It rebuilds the 22 required reference modules in a fresh temporary directory. `upper_scores_exact` establishes full coverage and exact classical scores on a bounded Jaccard-encoded graph. `upper_arithmetic_n14` bounds arithmetic operations in the deterministic reference algorithm by `C(K)n^14` for fixed dictionary cap `K` and `n > 0`. [Beta 9 encoded graph](AutoProjection.lean) · [Beta 10 extension](ProjectionDomain.lean)

投影验证脚本接收两个参数，即 Lean 可执行文件和已编译的独立 mathlib 工程目录。脚本在新临时目录中编译所需的 22 个模块。`upper_scores_exact` 证明编码图上的全部可达划分及其经典模块度都得到覆盖。固定字典上限 `K` 时，`upper_arithmetic_n14` 给出确定性参考算法 `C(K)n^14` 次算术操作的上界，适用于 `n > 0`。

```sh
git clone --depth 1 --branch v4.19.0 https://github.com/leanprover-community/mathlib4.git mathlib4
(cd mathlib4 && lake exe cache get)
python validation/check_projection_proof.py "$(cd mathlib4 && elan which lean)" mathlib4
```

## Leiden

Build the RBConfiguration reference model and run the six checks of principal moves, exact boundaries and refinement decisions. The completeness theorem covers the model with fixed input, ordering rules and outer iteration count. For a fixed iteration count its cost bound is `O(n^21)` candidate-score entries. The archive README gives the precise operational and arithmetic assumptions. [Leiden sources and archived compile log](MML_Leiden_Lean_proof.zip)

编译 RBConfiguration 参考模型，运行主移动、端点及细化规则的六项检查。模型的完备性定理固定输入、访问顺序规则和外层迭代次数。外层迭代次数固定时，其上界为 `O(n^21)` 个候选评分条目。归档内的 README 给出了操作规则及算术模型的详细前提。

```sh
python -m zipfile -e proofs/MML_Leiden_Lean_proof.zip build-leiden
(cd build-leiden/MML_Leiden_Lean && lake update && lake exe cache get && lake build && lake env lean -DwarningAsError=true --run LeidenExample.lean)
```

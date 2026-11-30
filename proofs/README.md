# Rebuild the MML Beta 10 proofs · 编译 Beta 10 证明

The bundle contains two Lean projects, the Beta 9 and Beta 10 Simple projection extensions, and the checker for those extensions. The commands below use a POSIX shell, Python 3, Git, and the Lean toolchain manager `elan`. Run each block from the directory containing `proofs/` and `validation/`. The first build fetches Lean and mathlib 4.19.0 and its dependencies.

证明包包含 Simple Louvain 和 Leiden 两个 Lean 工程，以及 Beta 9、Beta 10 的 Simple 投影扩展和验证脚本。下列命令使用 POSIX shell、Python 3、Git 和 Lean 工具链管理器 `elan`。每个代码块均从包含 `proofs/` 和 `validation/` 的目录开始执行。首次运行需要下载 Lean、mathlib 4.19.0 及相应依赖。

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

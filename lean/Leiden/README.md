# Exact Leiden resolution paths in MML Beta 5

[English](#english) · [简体中文](#简体中文)

## English

**Theorem.** Fix the support graph, starting partition, vertex and neighbor order policy, random seed, and positive iteration count. As the resolution ranges over all nonnegative reals, the adaptive rational enumerator returns exactly the raw partitions reachable by the Leiden model defined in [LeidenFlow.lean](LeidenFlow.lean). This is an equality of sets. It includes outputs attained only at one critical resolution. For any fixed postprocessing function of the raw labels and any filter on its outputs, applying both to the enumerated set gives exactly the eligible processed outputs. [Main theorem](LeidenFlow.lean) · [Postprocessing theorem](LeidenOutput.lean)

The graph uses one directed unit arc per nonzero matrix entry, including a diagonal entry when present. This models the Seurat 5.5 default `leidenbase` 0.1.36 RBConfiguration graph conversion. Let $M$ be the total number of arcs, $I(P)$ the number inside the groups of partition $P$, and $D(P)$ the sum, over groups, of total out-degree times total in-degree. The score used for comparison is $M I(P)-rD(P)$. For a symmetric support, each opposite direction counts separately. [Scoring and contraction](LeidenScore.lean)

1. **Local movement.** Visit an active queue of aggregate vertices. Consider neighboring groups and, when applicable, an empty label. The first maximal candidate wins. A move must exceed the starting quality by $10/2^{52}$ in the original RB units. Each accepted move strictly improves the quality. Other visits shorten the queue. The kernel checks a bound sufficient to finish the queue at every real resolution. For symmetric support, the scaled full-quality difference equals the implementation's affine block-move gain. [Decision rules](LeidenDecisions.lean) · [Queue proof](LeidenFlow.lean) · [Gain formula and threshold](LeidenGain.lean)
2. **Refinement and aggregation.** Start each refinement from the individual current-level units. A unit that still forms its own group can merge into a neighboring group within its coarse community. Zero gain is allowed and the last maximal candidate wins. The refined blocks form the next graph, inheriting the coarse partition. The two internal sums equal their sums on the lifted original vertices. Continued aggregation strictly reduces the number of units, so $n$ levels suffice for $n>0$. Repeat from the original support for the requested outer iterations. [Coarse boundaries and uncapped stopping rule](LeidenTermination.lean)
3. **Exact enumeration.** In this backend, shuffling controls visit order. Both stages consider neighboring communities. Every comparison that reads resolution compares affine functions of $r$. The local-move tolerance shifts one intercept by an exactly represented constant. The symbolic scan visits each necessary rational boundary and its right limit. A separate theorem covers any discrete controller using these comparisons with a uniform termination bound. Its state may include the entire RNG, queue, label stack, renumbering and adjacency caches. [Resolution scan](Enumeration.lean) · [Controller theorem](LeidenBridge.lean)

**Complexity.** `leiden_polynomial` proves an explicit operation bound for the formal adaptive scan. Its meter counts candidate entries in every executed exact-point and right-limit decision. Put $H=2(n^2+1)(n^4+1)$ and let $I$ be the fixed outer iteration count. The bound is

```text
2 I n [ (H+1)(n+1)(n+2) + n(n+1) ] (H²+1).
```

It has degree 21 in $n$ for fixed $I$. The estimate uses the square of a coarse upper bound on the score alphabet. The bound concerns candidate entries, a unit distinct from elapsed time and machine-level bit operations. [Formal meter and bound](LeidenCost.lean)

**Scope.** The operational model uses canonical group representatives and parameterized encounter order. The control theorem covers stateful alternatives satisfying its stated instruction and termination hypotheses. The C++ engine implements native-style RNG and mutable bookkeeping. Whole-program equality between this binary and the Lean model is outside the checked results. Exact arithmetic, the closed endpoint $r=0$, and the all-singleton convention are specified by MML. Leiden implementations using exponential, resolution-dependent weighted sampling during refinement require their own analysis.

## 简体中文

**定理。** 固定输入图、初始划分、顶点访问和邻居枚举规则、随机种子及外层迭代次数。对这里定义的 Leiden 模型，精确枚举器返回的原始划分集合，恰好等于分辨率 $r$ 取遍所有非负实数时能够得到的划分集合。仅在某个临界点出现的方案也包含在内。对原始标签应用固定的后处理，再按结果筛选，所有满足条件的输出同样得到完整覆盖。[完整性定理](LeidenFlow.lean) · [后处理推论](LeidenOutput.lean)

模型采用 Seurat 5.5 默认 `leidenbase` 0.1.36 的 RBConfiguration 输入。SNN 矩阵的每个非零位置贡献一条有向单位弧，非零对角贡献自环。设 $M$ 为总弧数，$I(P)$ 为划分 $P$ 的群内弧数，$D(P)$ 为各群总出度乘总入度之和。用于比较的分数是 $M I(P)-rD(P)$。[分数与收缩恒等式](LeidenScore.lean)

1. **主移动。** 顶点按队列访问，比较相邻群和允许的空群。在原始 RB 分数单位下，增益须严格大于 $10/2^{52}$。同分取先遇到的候选。每次实际移动都提高目标值，其余访问缩短队列。Lean 验证了队列的终止上界，以及对称图上 C++ 所用局部增益与完整分群分数差之间的恒等式，包括自环和收缩后的顶点。[移动规则](LeidenDecisions.lean) · [局部增益](LeidenGain.lean)
2. **细化及收缩。** 从当前各顶点分别成群开始，只将仍独立成群的顶点与同一粗群内的邻群合并。细化允许零增益，同分取最后遇到的候选。将细化群收缩成新顶点，继承已有粗群标签。当需要进入下一层时，顶点数严格下降；对于非空图，$n$ 个细胞最多需要 $n$ 层。每轮外层迭代从原图继续。[约束与终止证明](LeidenTermination.lean)
3. **枚举与复杂度。** 这一后端的随机性控制顶点顺序。两阶段均比较邻群，读入分辨率的判断都归结为比较一次函数。扫描同时检查端点与其右侧。固定迭代次数时，Lean 给出的保守上界为 $O(n^{21})$ 个候选评分条目，计量覆盖全部端点与右极限的求值。上方的显式多项式列出了计数方式。[扫描成本定理](LeidenCost.lean)

**证明范围。** 图上的操作模型采用规范化群标识，并将访问次序参数化。另一个定理允许队列、随机数状态、空标签栈、重编号及缓存全部进入离散控制状态，其前提是满足所列分数比较规则和统一终止界。C++ 使用原生风格的随机发生器和可变数据结构。生产程序与 Lean 模型之间逐条指令的等价性仍需单独的形式化。MML 将 $r=0$ 包含在定义域内；使用指数权重随机抽取细化目标的其他 Leiden 实现属于另一种模型。[离散控制器定理](LeidenBridge.lean)

## Reproduce · 复现

From the release proof archive with Lean and mathlib 4.19.0, run the commands below. The six executable checks use a two-vertex graph whose principal move changes at the exact rational boundary $2-10/2^{52}$. The test also distinguishes a zero-gain refinement from a zero-gain principal move. [Build log](COMPILE.log) · [Example](LeidenExample.lean)

```sh
lake update
lake exe cache get
lake build
lake env lean -DwarningAsError=true --run LeidenExample.lean
```

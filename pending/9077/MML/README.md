# MML · R 0.3.1.9014 (experimental)

[简体中文](#简体中文) · [English](#english)

## 简体中文

本实验版本在 Beta 13 基础上为 Simple 引擎增加 128 位整数路径，保留任意精度的分辨率端点。当原图边权种类较少时，用编号查表，并在合格的行上约分。各初始区间共享同一图分量的只读数据，R 结果按列生成。

安装 R 包 `MML`，用 `library(MML)` 加载。用 `MMLResults(obj)` 读取新生成或此前保存的 Seurat 对象中的分群结果。

普通调用 `EnumerateLouvain(obj, graph = "RNA_snn")` 会用默认的 `weights = "auto"` 建立一份可精确计算的稀疏图，再用 Simple Louvain 枚举。原图保存在 `obj[["RNA_snn"]]`。

- **多线程分配**。用 `workers` 设置线程数。默认以图中正边的单例临界分辨率估计初始切点，然后由各线程领取区间。某个区间出现独立分支后，空闲线程可以继承分叉时保存的分群状态，从下一步继续。通过 `workers = 6L` 可使用六个工作线程。最终按分辨率顺序汇总划分。

- **有理数性质**。轮到原图中的一个节点时，程序可以证明该节点在当前分辨率区间内都应该留群。单独成群的节点使用逐边预计算的阈值。多细胞群的节点比较原群得分的下界和所有正贡献总和的上界。证明成立即直接留下，其余访问沿候选群逐一比较。命中次数分别记录在 `settings$search_plan$root_threshold_stays` 和 `root_multicell_stays`，每次访问单独计数。

- **分叉延续**。一段分辨率内只要选择相同，就共用已完成的步骤。两端选出不同群时，先检查这两条得分线的交点。如果交点位于区间内部且两者在该点得分最高，就已确定左右两段各选谁。交点本身按原平局规则判定，可能选中第三个群。其余情形继续算完整的上包络。
- **换群重复**。记住每个节点连到各群的总边权。节点换群时，只更新受影响的记录。
- **缩图继承**。把群缩成新节点时，沿用或加总已有的连接权重。在上一层最后一轮，有些节点独自成群且决定留下。新一层第一轮轮到它时，如果它所在群的其余节点总权重仍为零，就可以直接沿用“留下”的决定。原因是几个原本得分都不大于零的目标群合起来，得分之和仍不大于零。

从 Beta 7 升级时，请从 `simple.control` 中删除 `branch_continuation`、`reuse_moves`、`contraction_inheritance`。旧脚本如果只设置了这三项，可以删去整个 `simple.control` 参数。如果另有 `workers` 或 `r_max` 等设置，请保留。结果中的 `settings$simple.control` 继续记录三项内置优化，方便读取历史结果的代码使用。在 `settings$search_plan` 中，`inheritance_candidates` 统计检查过的节点访问次数，`inherited_stays` 统计直接沿用“留下”决定的次数。

给定一张 Seurat SNN 图，MML 枚举只改变分辨率时指定的 Louvain 或 Leiden 算法可以返回的划分。默认保留至多 101 群的所有方案。设置 `max_clusters = 50` 可只考察至多 50 群的方案；`max_clusters = Inf` 枚举所有群数。参数 `r_max` 单独限制分辨率，包括指定的有限右端点。两种限制均可由研究者设定。

```r
library(MML)
obj <- EnumerateLouvain(obj, graph = "RNA_snn", workers = 1L,
                        max_clusters = 101)
out <- MMLResults(obj)
out$settings$auto_weights
out$auto_graph
out$settings$max_clusters
out$settings$search_plan
out$partitions
out$intervals
out$scores
out$recommendation
```

### 默认模式如何转换边权

常见 SNN 的边权位于 0 至 1 之间，缩放系数为 1。若有权重大于 1，`auto` 先用同一个 `scale = max(1, 最大非对角边权)` 除所有非对角边权，再选取分数。

- 省略 `k` 时，先寻找能匹配全图的最小 `k`，上限是 65536。对普通 SNN（`scale=1`），按标准双精度表示识别已保存的 Jaccard 表项。需要缩放时（`scale>1`），使用原始存储权重与缩放系数的精确比值判断能否匹配。需要近似时，比较 `k = 1,…,128` 的最大绝对误差，精确选择误差最小的表，并列取较小的 `k`。
- 显式给定正整数 `k` 时，直接采用 `min(k,65536)` 这张表。每条正边转换为最接近的 `t/(2k-t)`，其中 `t = 1,…,k`。当小数比较无法确定舍入前的比值在中点哪一侧时，使用原始存储权重与缩放系数精确比较。恰好等距时取较小的 `t`。例如原始边权为 7、15，指定 `k=4` 时，第一条边的比值 7/15 恰好在 1/3 与 3/5 正中，取 1/3。
- 例如，指定 `k=2` 且 `scale=1` 时，边权 0.36 会换成 1/3，差约 0.0267。无论这次转换的实际最大误差有多大，MML 都记录该误差并在转换后的图上继续枚举。零值保持为零，正对角元素设为 1，每条边仍连接同一对细胞。

`out$auto_graph` 保存转换后的稀疏图，枚举和经典模块度评分使用对应的精确分数。`out$settings$auto_weights` 给出 `selection`（精确匹配、最小最大误差或显式指定）、搜索上限 `initial_k_limit` 和 `k_limit`、实际采用的 `k_used`、缩放系数 `scale` 和边权变化统计。误差按转换前后保存的标准双精度值计算。每条无向非对角边只计一次。`edge_count` 是这些边的总数，`changed_edges` 是边权发生变化的数量，`max_abs_change` 是转换值与原始边权之间的最大绝对差，`max_scaled_error` 是转换值与缩放后的边权之间的最大绝对差。用 `weights="jaccard", k=20L` 可严格核验原图的权重是否与指定近邻数的分数一致。用 `weights="stored"` 并省略 `k` 可按原始双精度值的精确有理数表示枚举。

### 转换图满足多项式枚举的边权条件

将 `k` 固定在 65536 以内，所有可能的边权就来自一张与细胞数无关的有限分数表。乘以这张表的一个公分母后，边权都成为大小有界的整数。含 `n` 个细胞的无向图至多有 `n(n-1)/2` 条非对角边，因此整数总加权度至多为某个常数乘以 `n²`。新 Lean 定理从这样的编码图开始。只要图是对称的、计算时忽略对角线、边权由同一个 `1 ≤ k ≤ K` 编码，它就适用，输入仅需提供整数编码。对于固定硬上限 `K=65536` 和 `n>0`，即使 `k` 随图改变，`arithmetic_n14` 也给出同一上界 `C(K) n^14`。它计量确定性 Simple 参考算法在编码图上的算术操作，每次精确标量运算计为一步。`scores_exact` 证明评分表中恰好包含非负分辨率下所有可达划分及其经典模块度。[Simple 编码图证明](../proofs/AutoProjection.lean)

在软件中，`r_max` 和 `max_clusters` 可进一步限定输出。R/C++ 的图转换与程序执行另有实现测试，实际运行时间由计时得到。Seurat Louvain 的启动次数和迭代次数也是运行参数。Leiden 有独立证明，固定 `n.iter` 时其模型的界为 `O(n^21)` 个候选评分条目。[Lean 证明文件](../proofs)

`partitions` 给出保留的每种划分的细胞归属。`intervals` 列出产生这些划分的精确分辨率区间和端点，含仅在单个分辨率出现的方案。被排除的分辨率会在区间表中留下间隙。若所选范围内没有合格方案，细胞表仅保留细胞名，区间表和评分表均为零行，推荐状态为 `no_eligible_partition`。

经典模块度可用于给这些候选评分，`scores$is_max` 标记全部并列最优方案。若最早的最高分区间为左开，`recommendation` 给出下确界和一个实际可取的代表分辨率。评价其他性状时，可将任意指标应用于 `partitions` 中的同一批候选。

Simple 引擎根据输入边权与加权度计算可安全跳过的高分辨率段，并保留任何重新回到群数限制内的方案。`settings$r_max` 是用户选用的范围上限；`settings$search_plan` 记录扫描上界和端点是否包含。默认 `split_points = "auto"`，最多使用四个可用核心。显式指定 `split_points = c(0.5, 1, 2)` 可沿用旧版初始区间。使用 `workers = 1L, split_points = numeric(0)` 可执行单线程、单区间搜索。非对角边采用精确 Jaccard 权重或所存双精度值的精确有理表示。更多参数见 `?EnumerateLouvain`。

```r
ten <- VerifyLouvainExample("ten_cells")
hesc <- VerifyLouvainExample("hesc")
```

验证函数在内部显式使用 `max_clusters = Inf`，逐项检查完整参考路径。内置 HESC 图有 498 个细胞，完整路径含 975 种划分、992 段区间。

### Seurat 5.5 Louvain

```r
obj <- EnumerateLouvain(obj, graph = "RNA_snn", louvain_engine = "seurat",
    seurat.control = list(algorithm = 1L, modularity.fxn = 1L, n.start = 10L,
                          n.iter = 10L, random.seed = 0L, group.singletons = TRUE,
                          resolution = c("1/2", "4/5"), verbose = FALSE))
out <- MMLResults(obj)
out$raw$intervals
out$queries
out$query_idents
```

- **总控和搜索范围。** `louvain_engine = "simple"` 为默认值。只读取所选引擎的具名列表 `simple.control` 或 `seurat.control`。其中的 `graph`、`k`、`weights`、`split_points`、`r_max`、`workers`、`max_clusters` 优先于同名顶层参数。Simple 上述安全剪枝及之前的 Lean 证明适用于原算法。Seurat 引擎按输入图的列顺序编号，精确追踪优化器的比较、端点和右极限，包括各次启动之间的得分交点。运行量依赖实际轨迹。
- **优化器。** `algorithm = 1`（也可写 `"louvain"`）是原始 Louvain；`2` 增加多层细化。`modularity.fxn = 1` 使用经典度数零模型的分辨率形式，范围为 `[0,r_max]`（无限上界为开端点）；`2` 使用单位节点权重，范围为 `[0,min(r_max,1)]`。记录请求上限 `settings$r_max` 与有效上限 `settings$effective_r_max`。`n.start = 10`、`n.iter = 10`、`random.seed = 0` 分别指定启动次数、每次启动的最大外层迭代数和 Java 随机数种子；得分并列时保留最早的启动。最终方案始终另按经典模块度评分。
- **单例。** `group.singletons = TRUE` 依次将单细胞群分配给平均 SNN 连接最强的非单例群。并列按 R 默认采样规则和种子 1 选择，保留调用者的随机数状态。全部为单例时，原生 TRUE 分支可能因缺少接收群而报错；MML 在这里保留各单例。设为 `FALSE` 会沿用 Seurat 5.5 串行语义，将所有单例标记为同一类 `singleton`。原生多 worker 分支在调用 `GroupSingletons` 时省略这个参数；MML 所有线程数均使用显式选定的设置。无非对角边的图，MML 定义其优化器输出为所有细胞各自成群，随后应用同一后处理。
- **查询与输出。** `resolution` 默认为 `0.8`，也可传入向量、精确分数字符串或用 `NULL` 关闭查询；连续路径始终按有效范围枚举。结果 `raw$partitions` 保存按簇大小排序的原始编号加一，`raw$intervals` 为原始路径。`partitions` 是经单例处理、按最终群数筛选、重新统一编号的结果。`queries` 按输入顺序标记 `ok`、`filtered_max_clusters`、`outside_r_max` 或 `outside_modularity_domain`。成功查询的 `query_idents` 保存原生风格的标签，失败查询对应列为 NA；超出群数上限的域内查询仍有原始方案编号。
- **接口映射。** `graph.name` 和 `graph` 指向同一图。`cluster.name` 为每个查询命名一列，`verbose` 控制运行反馈。返回值位于 `object@tools`，保留原有活动身份类别。算法 3（SLM）和已弃用的 `method` 会报错。`temp.file.location` 可接收路径，内存模式不使用该路径；`edge.file.name` 仅接收空字符串或 NULL。
- **精度差异。** 两个细胞共享唯一一条边，权重为 `49/64`。使用 `weights="stored"`，取 `r=2`、算法 1、模块度 1、一次启动和迭代、种子 0。精确移动增益为 0，优化器保留两个单例。原生双精度计算产生约 `1.11e-16` 的正增益，优化器合并两者。这一差异在输入本身可以精确表示时也会出现。[Seurat R 接口](https://github.com/satijalab/seurat/blob/v5.5.0/R/clustering.R) · [原始优化器](https://github.com/satijalab/seurat/blob/v5.5.0/src/ModularityOptimizer.cpp)

### 用 algorithm = 4L 切换到 Leiden

在 Seurat 模式下，把参数列表中的 `algorithm = 1L` 换成 `algorithm = 4L` 或 `"leiden"`。下面在整个 `[0,1]` 上连续枚举，并额外查询两个精确的分辨率。

```r
obj <- EnumerateLouvain(obj, graph = "RNA_snn", louvain_engine = "seurat", r_max = 1,
    seurat.control = list(algorithm = 4L, random.seed = 1L, n.iter = 10L,
                          resolution = c("1/2", "4/5")))
out <- MMLResults(obj)
out$queries
out$raw$partitions
out$partitions
```

算法 4 实现 Seurat 5.5 默认的 `leidenbase` 0.1.36 RBConfiguration 路径。每个正的矩阵元素形成一条有向单位边，正对角元素形成自环。优化器在固定种子下重排访问顺序，按增益移动节点、在各粗群内细化，再收缩图。单例后处理和经典模块度评分使用所选模式的非对角边权，默认模式使用 `auto_graph`。同一条原始分群路径在不同的边权下可能得到不同的最终标签或评分。

`random.seed` 小于 1 时实际使用 1；`n.iter` 是外层迭代次数。该后端只运行一条随机轨迹，`n.start` 和 `modularity.fxn` 不参与 Leiden 优化。可用 `initial.membership`（从 1 编号）和 `node.sizes`（正整数）按图中细胞顺序设置初值。可选的 igraph 后端和 CPM 目标需采用不同的细化或目标函数，本版对这些参数组合给出明确报错。MML 以精确算术处理临界点，并将原生接口的正分辨率域延展至零。`max_clusters` 在单例处理后筛选最终方案，原始结果可在 `out$raw` 查看。

王俊博、李国斌、廖建友共同开发 MML，开发过程中使用 GPT-6.2 Astra 辅助。作者对报告的结果共同负责。论文正在写作中，引用前请联系作者。[王俊博](mailto:1124315977@qq.com) · [李国斌](mailto:434471183@qq.com) · [廖建友](mailto:liaojy3@mail.sysu.edu.cn)

## English

This experimental build extends Beta 13's Simple engine with 128-bit integer weights and preserves arbitrary-precision resolution endpoints. It uses a dictionary for small sets of original edge weights and cancels common factors on eligible rows. Initial search intervals share an immutable root for each graph component, and R results are built one column at a time.

Install the R package `MML` and load it with `library(MML)`. Use `MMLResults(obj)` to read clustering results from new or previously saved Seurat objects.

The ordinary call `EnumerateLouvain(obj, graph = "RNA_snn")` creates a sparse graph with the default `weights = "auto"` and enumerates the Simple Louvain path on it. The source graph is available as `obj[["RNA_snn"]]`.

- **Dynamic branch scheduling**. Set `workers` to the desired thread count. By default the planner estimates initial cuts from singleton thresholds of positive graph edges, then workers claim these intervals. When a decision splits an interval, an idle thread can resume an independent branch from the saved clustering state. For example, `workers = 6L` requests six workers. Results are assembled in resolution order.

- **Rational-weight properties**. At the original graph level, a node can stay throughout the current resolution interval when a bound certifies that no alternative wins. For a singleton the bound uses precomputed edge thresholds. For a node in a multicell community it compares a lower bound on the current community's score with an upper bound on the sum of all positive contributions. Other visits proceed to candidate comparison. The search plan reports certified visit counts in `root_threshold_stays` and `root_multicell_stays`.

- **Branch continuation**. Resolutions share their progress until their choices diverge. When the endpoint winners differ, the scanner first checks their crossing. If it lies inside the interval and their common score is maximal there, these two lines certify the winner on each side. The exact tie rule chooses the winner at the crossing itself, which can be a third group. Other cases use the full upper envelope.
- **Move reuse**. The scanner caches the total weight from a node to each candidate group and updates affected records after a move.
- **Contraction inheritance**. When a group becomes a single node, the scanner reuses or sums existing connection weights. A node that stayed alone in the final sweep of the previous level can reuse that decision on the first sweep of the new level if the remaining volume in its current group is zero. Every candidate group then combines targets whose previous scores were all nonpositive, so its score is also nonpositive.

To migrate from Beta 7, remove `branch_continuation`, `reuse_moves` and `contraction_inheritance` from `simple.control`. If these were its only entries, omit the entire list. Keep any other settings such as `workers` or `r_max`. For code that also reads historical results, `settings$simple.control` continues to record the three built-in features. Under `settings$search_plan`, `inheritance_candidates` counts visits checked for a reusable stay, and `inherited_stays` counts successful skips.

On a fixed Seurat SNN graph, MML enumerates the partitions returned by the selected fixed-rule Louvain or Leiden algorithm as resolution varies. By default it returns all partitions with up to 101 clusters. Choose `max_clusters = 50` for studies targeting up to 50 clusters, or `max_clusters = Inf` to include every cluster count. The independent resolution limit `r_max` includes a user-supplied finite endpoint. The first example above shows a serial run and the result tables stored in the Seurat object.

### How the default mode converts edge weights

Typical SNN weights already lie between zero and one, giving `scale=1`. When some weights exceed one, auto first divides all off-diagonal weights by the same `scale = max(1, largest off-diagonal weight)` before choosing fractions.

- With `k` omitted, auto searches for the smallest compatible dictionary up to 65536. For an ordinary SNN (`scale=1`), it recognizes Jaccard fractions stored as their canonical binary64 values. For `scale>1`, it checks whether each exact ratio of the stored weight to the scale is a dictionary entry. When approximation is needed, it compares the maximum absolute errors for `k = 1,…,128` exactly. A tie goes to the smaller `k`.
- Supplying a positive integer `k` selects the table for `min(k,65536)`. Each positive edge takes the closest fraction `t/(2k-t)` for `t = 1,…,k`. If rounding obscures which side of a midpoint contains the ratio, the comparison uses the original stored weight and scale exactly. A midpoint tie goes to the smaller `t`. For weights 7 and 15 with `k=4`, the ratio 7/15 is halfway between 1/3 and 3/5 and maps to 1/3.
- For example, with `k=2` and `scale=1`, an edge of weight 0.36 becomes 1/3, a difference of about 0.0267. MML records the actual maximum error and enumerates the transformed graph for any error magnitude. Zeros stay zero, positive diagonal entries become one, and every edge still connects the same pair of cells.

`out$auto_graph` stores the transformed sparse graph. Enumeration and classical modularity scoring use its associated exact fractions. Inspect `out$settings$auto_weights` for the selection method (`exact_match`, `minimax` or `supplied`), the limits `initial_k_limit` and `k_limit`, the selected `k_used`, `scale` and diagnostics. The reported errors compare the standard double values stored before and after conversion. Each undirected off-diagonal edge is counted once. `edge_count` counts all such edges, and `changed_edges` counts those whose weights changed. `max_abs_change` compares transformed and original weights. `max_scaled_error` reports the largest absolute difference between transformed and scaled source weights. Use `weights="jaccard", k=20L` to require an exact encoding at a known construction count. Use `weights="stored"` and omit `k` to enumerate using the exact binary rationals stored in the source graph.

### The transformed graph meets the weight condition for polynomial enumeration

With `k` capped at 65536, all possible edge weights come from a finite list of fractions independent of cell count. A common denominator converts them to bounded integers. A graph on `n` cells has at most `n(n-1)/2` undirected off-diagonal edges, so its total weighted degree after this conversion is bounded by a constant times `n²`. The new Lean theorem starts from any such symmetric encoded graph, ignoring the diagonal. Its input consists of the integer codes. These may come from neighbour lists or directly from projected weights. For fixed `K=65536` and `n>0`, `arithmetic_n14` gives a uniform bound of `C(K) n^14` even when the selected `k ≤ K` differs between graphs. This counts arithmetic operations of the deterministic Simple reference algorithm on the encoded graph, charging one step for each exact scalar operation. The `scores_exact` theorem shows that the scored rows contain precisely the partitions reachable at nonnegative resolutions, each with its classical modularity. [Simple encoded-graph proof](../proofs/AutoProjection.lean)

In the package, `r_max` and `max_clusters` can further restrict the output. Input conversion and the production R/C++ binary are tested separately from the reference cost model. Seurat Louvain also has separate start and iteration settings. A separate Leiden proof bounds its model by `O(n^21)` candidate score entries for fixed `n.iter`. [Lean proof files](../proofs)

`partitions` contains cell memberships for each retained partition. `intervals` reports the exact endpoints and boundary inclusion flags for the retained partitions, including single points. Excluded resolutions can leave gaps. If the requested domain has no eligible partition, the cell table contains only cell names, both the interval and score tables have zero rows, and the recommendation status is `no_eligible_partition`.

Classical modularity is an optional score. The `scores$is_max` flag identifies all tied maxima among retained candidates. When the first maximizing interval is open on its left, `recommendation` reports the infimum and an attainable representative resolution. Researchers can also apply another score directly to the memberships in `partitions`.

The Simple engine uses input edge weights and weighted degrees to certify a high-resolution tail that it can skip, and retains qualifying partitions even if they reappear after cluster count exceeds the cap. `settings$r_max` records the requested resolution limit. `settings$search_plan` describes the upper scan boundary and its inclusion flag. The default is `split_points = "auto"` with up to four available cores. Set `split_points = c(0.5, 1, 2)` to reproduce the earlier initial ranges. Use `workers = 1L, split_points = numeric(0)` for a serial, unsplit search. Off-diagonal weights use exact Jaccard fractions or the exact rational representation of stored doubles. See `?EnumerateLouvain` for all arguments.

The second example above verifies both offline datasets. The verifier uses `max_clusters = Inf` internally to compare against the full reference paths. The 498-cell HESC graph has 975 distinct full-path partitions and 992 resolution segments.

### Seurat 5.5 Louvain

The Seurat example above runs algorithm 1 with ten starts, requests exact partitions at two resolutions and returns the complete continuous path.

- **Engine and domain.** `louvain_engine = "simple"` is the default. Only the selected named list, `simple.control` or `seurat.control`, is evaluated. Its `graph`, `k`, `weights`, `split_points`, `r_max`, `workers` and `max_clusters` override the corresponding top-level settings. The Simple certificate and the existing Lean proof concern the original algorithm. The Seurat engine numbers cells in graph column order and traces optimizer comparisons at exact points and their right limits, including crossings between restart score lines. Computational cost depends on the executed traces.
- **Optimizer.** `algorithm = 1` (also `"louvain"`) selects original Louvain and `2` adds multilevel refinement. `modularity.fxn = 1` uses degree weights over the requested domain. With `2`, node weights are one and the domain ends at `min(r_max, 1)`, inclusive. Inspect `settings$r_max` and `settings$effective_r_max` for the requested and effective limits. Defaults are `n.start = 10`, `n.iter = 10` (maximum outer iterations per start) and `random.seed = 0` (Java RNG). The earliest start wins equal scores. Final partitions are separately scored by classical modularity.
- **Singletons.** With `group.singletons = TRUE`, each singleton is assigned in turn to the nonsingleton group with the highest mean SNN weight, with R's default sampling rules and seed 1 for ties. MML preserves the caller's RNG state. With all cells singleton, native TRUE can fail for lack of a recipient; MML retains the separate cells. `FALSE` pools singletons under the label `singleton`, following Seurat 5.5's sequential branch. Its native multiworker branch omits this argument in the postprocessing call; MML honours the selected setting with any worker count. On a graph without off-diagonal edges, MML defines an all-singleton raw result and applies the selected postprocessing.
- **Queries and output.** `resolution` defaults to `0.8`; supply a vector or exact fraction strings for additional queries, or `NULL` for none. The effective continuous domain is always enumerated. `raw$partitions` stores the size-ordered raw optimizer IDs plus one and `raw$intervals` stores their path. `partitions` stores distinct, canonically numbered final assignments after postprocessing and the cluster cap. `queries` preserves input order and reports `ok`, `filtered_max_clusters`, `outside_r_max` or `outside_modularity_domain`. `query_idents` stores native-style factor labels for successful queries and NA for unavailable results. In-domain filtered queries retain a raw ID.
- **Argument mapping.** `graph.name` aliases `graph`; both must select the same input. `cluster.name` names query columns and `verbose` controls feedback. Results go into the object's tools slot, preserving its active identities. Algorithm 3 (SLM) and the deprecated `method` raise an error. `temp.file.location` accepts a path for compatibility and has no effect on in-memory computation. `edge.file.name` accepts only NULL or an empty string.
- **Arithmetic.** For two cells joined by a single edge of weight `49/64`, set `weights="stored"` and take resolution 2, algorithm 1, objective 1, one start and iteration, and seed 0. The exact move gain is zero and the optimizer returns two singletons. Native double arithmetic gives a positive gain of about `1.11e-16` and merges the cells despite the exactly representable inputs. [Seurat R interface](https://github.com/satijalab/seurat/blob/v5.5.0/R/clustering.R) · [Original optimizer](https://github.com/satijalab/seurat/blob/v5.5.0/src/ModularityOptimizer.cpp)

### Switch to Leiden with algorithm = 4L

In Seurat mode change `algorithm = 1L` to `algorithm = 4L` or `"leiden"`. The example enumerates the entire closed interval and looks up two rational resolutions.

```r
obj <- EnumerateLouvain(obj, graph = "RNA_snn", louvain_engine = "seurat", r_max = 1,
    seurat.control = list(algorithm = 4L, random.seed = 1L, n.iter = 10L,
                          resolution = c("1/2", "4/5")))
out <- MMLResults(obj)
out$queries
out$raw$partitions
out$partitions
```

Algorithm 4 follows Seurat 5.5's default leidenbase 0.1.36 RBConfiguration route. Every positive matrix entry is one directed unit arc, and positive diagonal entries are loops. Using a fixed seed, the optimizer shuffles visits, moves vertices, refines communities under the coarse partition and aggregates the graph. Singleton postprocessing and classical modularity scoring use the off-diagonal weights of the selected mode, including those of `auto_graph` in the default mode. Changing weights can therefore affect final labels and scores even when the raw optimizer path is identical.

Seeds below one map to one. `n.iter` specifies the number of outer iterations. This backend uses a single trajectory independently of `n.start` and `modularity.fxn`. Supply `initial.membership` as one-based group IDs and `node.sizes` as positive integers in graph column order. The alternative igraph backend and CPM objective raise an explicit error. MML uses exact arithmetic at breakpoints and extends the native positive resolution domain to zero. The `max_clusters` filter applies after singleton handling. Raw optimizer assignments are available in `out$raw`.

Junbo Wang, Guobin Li and Jianyou Liao developed MML with assistance from GPT-6.2 Astra. The authors take joint responsibility for the reported results. The manuscript is in preparation. Please contact the authors before citing. [Junbo Wang](mailto:1124315977@qq.com) · [Guobin Li](mailto:434471183@qq.com) · [Jianyou Liao](mailto:liaojy3@mail.sysu.edu.cn)


### Deeper branch continuation

The Simple engine saves up to eight additional branch positions when the resolution splits repeatedly. All workers and graph components in one call share a 512 MiB allowance for these optional snapshots. The allowance accounts for the parent arrays, interval bounds and shared contracted graphs. When it fills, the exact single-leaf scan continues from the existing parent. This optimization operates on the fixed-width 64-bit and 128-bit graph paths. The public API, resolution endpoints and the default `max_clusters = 101` retain their previous behavior.

### 多层分叉接续

当分辨率区间连续分叉时，Simple 引擎最多多保留八层计算位置，让相邻结果从最近的共同分叉处继续。一次调用中的所有线程和连通分量共享 512 MiB 的可选快照额度，计入父状态数组、精确端点和因此保留的缩图。额度用满时，程序从已有父状态逐个完成剩余区间。此优化用于 64 位和 128 位定长整数路径，公开接口、分辨率端点规则和默认群数上限 `max_clusters = 101` 均沿用原设置。


### Finishing a stable level before contraction

After a complete sweep in which every unit stays, the Simple engine can certify that the new units would all stay separate after contraction. Pairs involving an old singleton already satisfy the condition. The engine checks the remaining weighted connections at the exact lower resolution, preserving point ties and the full degree of every new unit. A successful certificate records the same canonical cell labels immediately. The public API and the default `max_clusters = 101` retain their previous behavior.

### 在构建缩图前结束已稳定的分群

当一轮扫描中所有节点都留下时，Simple 引擎可以进一步判定缩图后是否还会发生合并。旧层独自成群的节点已在刚完成的扫描中通过检查，只需在分辨率区间左端核对其余群对之间的连接。若全部通过，直接登记这一段的细胞归属与精确端点。公开接口和默认的 `max_clusters = 101` 沿用原设置。


### Certifying small groups before contraction

At a stable level, the Simple engine can finish a bounded resolution interval by tracking small connected sets of coarse units. It preserves full weighted degrees and the original visit order. Each move must choose the same group at both ends of the interval, including the specified endpoint tie rules, and beat every possible outside move. A confirmed trajectory yields the final cell labels immediately. Larger sets and uncertain trajectories follow the existing full calculation. The public interface stays the same.

### 在缩图前确认小块内的最终分群

当前层稳定后，Simple 引擎可在有限分辨率区间内追踪相连的小块。每个小块都沿用全图度数和原访问顺序。每一步在两端都要按端点规则选中同一群，并确认块外的群无法胜出。全部通过便可以直接确定最终细胞归属。大块和有不确定性的轨迹继续原有完整计算。公开调用方式沿用上版。


### Sharing a cell's decision between adjacent resolution intervals

When two adjacent branches visit the same cell, Simple can compute its next group once. It verifies that the cell and its neighbors have matching group assignments, the candidate groups have equal volumes, and the same group wins at both ends of the combined interval. Each branch follows its own saved position if a later decision diverges. Fully identical states can continue together. The optional extra state draws from the existing plan-wide memory allowance.

### 两个相邻分辨率区间可以共算一个细胞的下一步

当两个分支轮到同一个细胞时，Simple 检查细胞与邻居的群号、候选群体量，以及合起来的区间两端选中的群。条件全部相同时只算一次。后续选择出现差别时，两边从各自停下的位置接着走。两个分支的状态完全相同时可以合并后续计算。额外状态使用整项任务已有的共享可选内存额度。


### Three or four adjacent paths can share a cell's decision

When one of two adjacent Simple paths forks again, the scanner can continue up to four neighboring resolution intervals together. It compares complete candidate scores at the exact boundaries, retains singleton endpoints, and resumes each saved path at its own cell. The same rule applies inside the bounded-memory prefix scan and the native worker pool. Optional state and retained rows use a plan-wide allowance. The public arguments and four result tables follow the previous release.

### 三至四个相邻分辨率区间可以共算一个细胞的选群

两个相邻分支中的一支又分叉时，Simple 能同时跟踪至多四个相邻区间。程序用各区间的精确边界核对候选群得分，保留只出现在单个端点的结果。各条路径可从自己当前的细胞继续，在前缀扫描和原生线程池中都沿用同一规则。额外状态与暂存行使用整张计划共享的额度。公开参数及四张返回结果表沿用上一版。


### Shared memory for optional search snapshots

The Simple engine shares one optional snapshot allowance across the workers and components of each search plan. The default is 512 MiB. Before enumeration, for example, call `Sys.setenv(MML_OPTIONAL_MEMORY_MIB = "2048")` to allow up to 2048 MiB of optional state. A value of `"0"` disables this pool. `Sys.unsetenv("MML_OPTIONAL_MEMORY_MIB")` restores the default. Each new plan reads the setting once. For a result returned by `MMLResults()`, `result$settings$search_plan$optional_memory` gives the allowance, peak reserved bytes, reservation requests and denials. Total process memory also includes the graph, working arrays and output. Whether a larger pool speeds up a search depends on the graph and the workload.

### 各线程共享的可选快照内存

Simple 引擎的每个搜索计划共用一个内存池，所有线程和连通分量都从这里申请可选快照。默认额度为 512 MiB。计算前可运行 `Sys.setenv(MML_OPTIONAL_MEMORY_MIB = "2048")` 将额度设为 2048 MiB，设为 `"0"` 关闭此池，运行 `Sys.unsetenv("MML_OPTIONAL_MEMORY_MIB")` 恢复默认值。每个新计划读取一次设置。从 `MMLResults()` 取得结果后，`result$settings$search_plan$optional_memory` 列出额度、实际预留峰值、申请次数与拒绝次数。进程总内存还包括图、工作数组与输出。更大额度的速度收益取决于输入图和搜索区间。


### Shared reverse-edge lookup

For eligible packed 128-bit Simple graphs, a root stores a one- or two-byte index per direction. It gives each move the reverse weight in the neighbor's exact integer units and its pending-update capacity. All threads reuse the immutable root. Each plan allows up to 96 MiB of managed storage for construction and retention. The existing exact traversal handles roots with small edge counts, excessive dictionary size, or unavailable storage. Search metadata reports this separate graph allowance, retained bytes and number of constructed roots in `settings$search_plan$reverse_edge_layout`.

### 各线程共用的反向边查找表

在符合条件的 128 位 Simple 原图上，每条有向记录用一或两个字节指出邻居所需的精确整数边权和待更新容量。同一原图的线程复用同一份表。每项计划为建表和保存查找表合计留出 96 MiB 的额度。小图、字典容量超限和内存申请失败时沿用原有精确遍历。`settings$search_plan$reverse_edge_layout` 给出查找表额度、保留字节数和已建表的原图数。


### Version 0.3.1.9062

On a packed 128-bit Simple input with a reverse edge table, MML looks up the reverse weight when a neighbour's row cache can use it. Every neighbour still receives the original forward update, in the same order. This build uses the existing exact scoring, tie rules and output formats. Set `MML_DISABLE_DEFERRED_REVERSE=1` before starting R to compare with the earlier traversal.

对于带有反向边索引的 128 位 Simple 原图，MML 在邻居的缓存确实需要记录时才查反向边权。每个邻居仍按原顺序接收正向更新。精确评分、平局和输出规则保持一致。可在启动 R 前设置 `MML_DISABLE_DEFERRED_REVERSE=1` 来对照之前的遍历。

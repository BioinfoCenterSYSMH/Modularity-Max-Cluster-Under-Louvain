# Resolution intervals for Seurat Louvain decisions

[简体中文](PROOF.zh-CN.md)

**Node choice.** Fix the state just after node $u$ is removed from its old group. A candidate group $c$ has score $S_c(r)=A L_c-r B_u V_c$, where $L_c$ is the total incident weight from $u$ to $c$, $V_c$ is its current mass and the positive factors $A,B_u$ are shared by all candidates for this visit. In the implementation the corresponding names are `edge_factor` and `level.mass[u] * mass_factor`. A node with no neighbors uses the original empty-group rule. The extra candidate with ID −1 has score zero and takes priority in an exact tie at zero. Positive-score ties go to the smaller community ID.

At $r=p/q$, with $q>0$, compare the integer values $qS_c(p/q)$. At a right limit compare value first, then slope, then ID. The smaller mass gives the larger slope for a node with neighbors. Keep the exact-point winner as well. When the selected ID is −1, all actual lines are nonincreasing and lie at or below zero, so this choice remains valid to the right. The original empty-group stack supplies the actual destination.

Suppose $w$ wins at the right limit. A competitor of mass at least $V_w$ has a slope at most that of $w$, so its gap from $w$ cannot shrink. For each competitor $c$ with $V_c<V_w$, equality occurs at

$$
r_c=\frac{A}{B_u}\frac{L_w-L_c}{V_w-V_c}.
$$

The right-limit rule implies $r_c>p/q$. Include the zero candidate among these comparisons. If $V_w=0$, all other masses are at least as large. Otherwise the smallest ratio gives the first possible change of winner. The implementation compares ratios by exact integer cross multiplication. On the open interval up to that crossing the same group wins. The first crossing itself is available for an exact-point decision, including a label attainable only at that point.

**One random start.** Assume all decisions up to a given visit agree. The groups, masses, empty-group stack, reduced graph and Java random state used for the next operation agree by deterministic update. The preceding comparison establishes the next choice. Induction through visits, contractions, multilevel refinement and outer iterations therefore establishes the entire execution on the intersection of these intervals. At the left endpoint, the induction also holds when all exact-point winners agree with the corresponding right-limit winners. This establishes a reusable result consisting of the final labeled partition, the two integer coefficients of its quality function, and the outgoing Java random state.

**Multiple starts and interval boundaries.** Every start begins from the singleton partition on the same ordered graph. An interval worker may reuse a result for the same start index if the incoming 48-bit RNG state matches and the resolution belongs to the certified interval. The upper endpoint is excluded from reuse. The lower endpoint permits a point lookup only when the exact-point decisions also agree. On a hit the next start receives the stored outgoing RNG state. On a miss the optimizer executes the start. Within the intersection of the start certificates, each start's final quality is affine. Comparing these lines in start order records possible changes in the best start and gives the earlier start priority on a tie. The exact point and the open interval to its right are emitted in the original order. Independent interval workers merge their results in increasing resolution order.

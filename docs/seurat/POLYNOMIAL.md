# All partitions reachable by Seurat Louvain can be enumerated in polynomial time

[简体中文](POLYNOMIAL.zh-CN.md)

Each time a node chooses a group, the algorithm compares straight lines. As resolution changes, a choice can change only where two relevant lines tie. The proof bounds two quantities. How many distinct crossing points can occur across all possible runs? How many steps can a single run take between two consecutive crossings?

## Theorem and scope

Consider an SNN graph with $n$ cells and $m$ undirected edges of positive weight. Ignore the diagonal. The edge weights come from a Jaccard table with a fixed neighbor count $k$, or from tables with a fixed upper bound on $k$. Fix the cell order, random seed, permutation generator, tie rules and singleton handling. Each resolution starts with the same seed. At a given resolution, successive starts consume random numbers from the same stream. Let the number of starts $S$ and the outer iteration limit per start $I$ be constant or grow at most polynomially in $n$.

For MML's exact-arithmetic Seurat Louvain algorithm 1 and algorithm 2 with multilevel refinement, a polynomial-time algorithm can list every distinct result and its exact resolution intervals, including results attained at a single point. It can also return the raw labels, the partitions after singleton handling, classical modularity and the recommendation. Objective 1 covers all nonnegative real resolutions. Objective 2 covers $[0,1]$ under the Seurat interface. The proof also applies to the algebraic extension of objective 2 to all nonnegative resolutions.

The permutation rule is fixed. Runs at different resolutions can consume different numbers of random draws even with the same seed. Enumerating all seeds, scoring with arbitrary user functions and allowing neighbor tables of unbounded input length each require separate analysis. The argument below is a mathematical proof. The existing Lean operation bound for the Simple engine has its own scope.

## 1. Bound the set of possible crossings

Express the edge weights as integers in units of $1/U$, taking $U$ to be the least common multiple of their denominators, or 1 for an empty table. For fixed $k$, a constant bounds $U$. Write $T=2\sum_{i<j} w_{ij}=O_k(m)$. For a partition $P$, let $X(P)$ be the sum of within-group edge weights counted in both directions, $Y(P)$ the sum of squared group masses and $M$ the total mass of the graph.

| Objective | Cell mass | $M$ | $A$ | $B$ |
|---|---|---|---|---|
| 1 | Weighted degree | $T$ | $T$ | 1 |
| 2 | 1 | $n$ | 1 | $U$ |

Comparing random starts is equivalent to comparing $F_r(P)=A X(P)-r B Y(P)$. The gain from a move is the difference between the values for two partitions. When choosing a destination for a node, doubling each candidate score and adding the same constant gives the corresponding value of $F_r$. Placing the node in a group of its own has candidate score zero. Contraction adds edge weights and masses separately. Contributions internal to a contracted node cancel in comparisons. Thus the representation applies on the original graph, at every contracted level and during refinement on the way back to finer levels.

The two integers satisfy $0\le X\le T$ and $0\le Y\le M^2$. Set $L=(T+1)(M^2+1)$. Every isolated nonnegative root of a comparison belongs to

$$
\left\{\frac{A p}{B q}: 0\le p\le T,\quad 1\le q\le M^2,\quad p,q\in\mathbb Z\right\}.
$$

Constant comparisons and permanent ties follow the original rules. An edgeless graph returns its deterministic result directly. The number of possible roots is at most $L$ even before the visit order is known.

Sort and deduplicate these fractions. Evaluate each point separately and evaluate one rational representative of each intervening open interval. For the final unbounded interval, take its left endpoint plus one. Consider two resolutions in the same open interval. If all operations so far agree, the labels, group masses, visit position, empty-group stack and random generator state agree. The next comparison has no root inside the interval, so the next decision agrees as well. The next random operation uses the same state and arguments. Induction applies across all levels, iterations and starts. Finally, compare the score lines of the starts, resolving a tie in favor of the earlier start. Evaluating the exact points separately captures isolated outcomes. The implementation tracks only the next relevant boundary along the current execution. The [proof for individual node decisions](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/blob/df6adf97fbeed82f116329a4c1114104c95b3df5/pending/9078/PROOF.md) establishes this equivalent procedure.

## 2. Bound the number of moves, including ties

Fix a resolution. After a node leaves its source group temporarily, the empty-group option has score zero. Whenever returning to the source has positive score, the source must be among the candidates. Every actual move therefore leaves $F_r$ unchanged or increases it. Within an outer iteration, all levels preserve the objective on the original graph. Contraction and the return to finer levels change only its representation. There are at most $L$ possible pairs $(X,Y)$, so at most $L$ strict improvements across all levels of the iteration. The same argument applies to a right limit by choosing a representative sufficiently close to the point on its right.

Consider one local moving phase on $h\le n$ nodes. Let $s$ count strict improvements. The remaining actual moves fall into two classes.

1. At score zero the empty-group option takes priority. If the node was alone, its group ID has just been pushed onto the empty-group stack and is immediately reclaimed. The node has made no actual move. Otherwise it splits off to form a new group, increasing the number of nonempty groups by one. Only a strict improvement can reduce this count, by at most one per move. Thus the number of these splits satisfies $e\le h+s$.
2. In a positive tie with the source, the source still contains other nodes. An actual move goes to a smaller group ID. The sum $H$ of group IDs over all nodes at this level drops by at least one. Initially $0\le H<h^2$. Each strict improvement or split increases $H$ by at most $h$. Thus at most $h^2+h(s+e)$ moves can occur on positive ties.

Group IDs are compacted only at the end of the local moving phase. The phase therefore makes $O(h^2+hs)$ actual moves. Each recursive descent reduces the node count by at least one. Each level has at most one local moving phase before contraction and one refinement phase on return. An outer iteration thus has at most $2n$ local moving phases. Summing over them gives $O(n^3+nL)$ actual moves per outer iteration.

Each phase cycles through a permutation. Between successive moves or before termination, the algorithm visits at most one full cycle of nodes. A cycle scans each node and adjacency entry at most once, costing $O(n+m)$ elementary operations. Accumulating candidates and constructing a contracted graph with arrays that clear only the touched positions keeps each contraction within the same bound. Scoring one start requires one more graph scan.

## 3. Handle singletons and assemble the output

For a fixed raw labeling, the order of the singletons and recipient groups is fixed. For each singleton, divide the total link weight to each recipient by its current number of cells. Compare these means by integer cross multiplication. Update the recipient's size and the cell assignment immediately after each transfer. The fixed tie rule selects among tied recipients. The all-singleton case and the option to disable reassignment also depend only on the labels. Each raw labeling costs $O(n^2+m)$ operations and introduces no new crossing. The cap applies to the final group count. The [lower-bound proof](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/blob/df6adf97fbeed82f116329a4c1114104c95b3df5/pending/9079/PROOF.md) identifies entire ranges that can be skipped safely. Canonicalizing labels by first occurrence, deduplicating complete vectors exactly, joining adjacent intervals, computing classical modularity and comparing tied optima all take polynomial time. The interface reports classical modularity as undefined for an edgeless graph.

## 4. Time bound and computational model

A conservative arithmetic operation bound for this reference algorithm is

$$
O\!\left(S I (n+m)L(n^3+nL)\right).
$$

The bound includes sorting, singleton handling at each evaluation, standard output and dictionary-based deduplication of label vectors. With fixed numbers of starts and iterations, the general bound is $O_k(n^{15})$ for objective 1 and $O_k(n^{11})$ for objective 2. If the actual number of positive edges satisfies $m=O(n)$, both objectives admit the bound $O_k(n^8)$. These worst-case bounds establish polynomial time. Actual running times require measurement.

Reduced fractions for crossings, rational midpoints of adjacent crossings, scores and cross products use a fixed number of integers of polynomial magnitude. Their bit lengths are $O_k(\log(n+2))$. Exact integer arithmetic adds at most a polylogarithmic factor. Additional queries, split points and finite range limits incur separate costs according to their number and encoding lengths. For arbitrary binary inputs $S,I$, the displayed bound depends on their numerical values.

The displayed exponents allow $O(h)$ work to generate a permutation of $h$ nodes and $O(1)$ per lookup of a fixed tie draw. Any other deterministic polynomial-time generator contributes its own cost and preserves polynomiality. The Java-compatible generator uses a full-period 48-bit linear congruential state. Within the supported integer range, rejection sampling takes at most one fixed period. The mathematical model may also fix a deterministic polynomial-time permutation generator and a table of tie draws indexed by the number of tied groups. For each recipient tie, MML draws from the same initial seed, so at most $n$ table entries suffice. Only the permutations generated by the fixed rule enter the enumeration. The theorem concerns the mathematical model, independently of the capacity of R matrices or the memory available on a particular computer.

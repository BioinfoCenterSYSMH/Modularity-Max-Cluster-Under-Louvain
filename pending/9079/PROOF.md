# When can a Seurat Louvain resolution interval be omitted?

[简体中文](PROOF.zh-CN.md)

The cap applies to the groups **after** singleton handling. The default output includes every optimizer labeling. Only the final-only option can discard the search for a whole interval. The arguments below apply to the exact Seurat Louvain engines 1 and 2 and their two objectives.

## 1. Count groups before assigning singletons

Let $m$ be the number of groups of size at least two, $s$ the number of singleton groups, and $n$ the number of vertices. With singleton reassignment on, each singleton joins one of the original $m$ recipient groups. None of the recipients loses a member. Hence the final count is $m$ when $m>0$ and $n$ when $m=0$, by MML's all-singleton rule. With reassignment off, the singletons share a common label, giving $m+\mathbf{1}_{s>0}$. During a scan of a fixed labeling, the number of labels seen at least twice can only increase. The scan may reject the labeling as soon as this count exceeds the cap.

This check precedes the sequential recipient calculation. Tie draws depend only on the number of tied recipients, with the same fixed R seed restored on each draw. Omitting the calculation for a filtered labeling therefore leaves every retained draw unchanged. The default mode still stores raw IDs and intervals for filtered queries.

## 2. A lower bound valid for every random start

Use integer edge weights $w_{ij}$ in units of $1/U$ and ignore the diagonal. Write

$$b_{ij}(r)=A w_{ij}-r B d_i d_j \quad(i\ne j).$$

For objective 1, $d_i$ is the weighted degree, $A=\sum_i d_i$ and $B=1$. For objective 2, $d_i=1$, $A=1$ and $B=U$. A nonedge has weight zero. At a fixed $r$, form the graph of pairs with $b_{ij}(r)>0$. Let $h$ count components containing an edge and $z$ count isolated vertices.

**Claim.** Each component containing a positive edge contributes at least one nonsingleton to the result of every start, and all $z$ isolated vertices remain singletons before postprocessing.

**Proof.** Initially each vertex is alone. An optimizer node represents a set of original vertices, and the score for joining a disjoint group is the sum of $b_{ij}$ over the cross pairs. Contraction adds masses and weights and thus preserves this identity. Between different components the sum is nonpositive. Seurat's zero alternative takes precedence over all zero scores. Therefore a positive move stays inside one component, while a zero alternative leaves the node alone. This induction applies also to refinement, later outer iterations and isolated vertices.

For each component, sum $b_{ij}$ over unordered pairs in the same current group. A move changes this sum by the selected score minus the score for rejoining the source after removal. A nonempty source with positive score must be a candidate. Otherwise the zero option is at least as good as the source. Thus this sum never decreases. At the first visit to a vertex of a nontrivial component in the first sweep, all vertices in that component are singletons. A positive edge gives a strictly improving choice. Every vertex is visited in the first sweep since the stability counter starts at zero and increases by at most one per visit. Each nontrivial component now has strictly positive internal sum. Contraction preserves the induced original partition, and subsequent moves preserve positivity. A component of singletons has sum zero, proving the claim.

Consequently a lower bound for the final count is $h$ with reassignment on and $h>0$, or $n$ if $h=0$. With reassignment off it is $h+\mathbf{1}_{z>0}$. Every start obeys the bound, including any tie for best score. If this lower bound exceeds the cap, final-only execution can skip that entire range.

## 3. Endpoints, starts and omitted ranges

An edge is positive precisely for $r<A w_{ij}/(B d_i d_j)$. The implementation sorts these rational thresholds exactly and inserts edges in decreasing order using union-find. Equal thresholds enter together. At equality the edge is absent, so a stored exclusion contains its left endpoint and excludes its right endpoint. Execution intersects the exclusion with the requested domain. If a threshold equals the finite query limit, the scanner treats that point separately. The filtered marker participates in interval and query routing only. A discarded point between two equal partitions remains a gap.

On the remaining intervals every random start executes in its original order, with its incoming and outgoing Java random state. Each fixed start trace has a fixed final group count. If all starts exceed the cap on their common certified interval, a switch between their score lines can only switch between filtered results. In this case the move breakpoints and exact endpoint rules suffice. With any eligible start, every start takes part in the original score comparison, including ineligible competitors. The cap applies to the winning start. The earlier start wins an exact tie. [Start and endpoint proof for 9078](../9078/PROOF.md)

## 4. Integer comparison filter

When the total integer weighted degree is below $S=2^{63}$, each link sum and mass fits in 63 bits, including after contraction. Unit masses also satisfy the bound. Other graphs use arbitrary precision. For a visit with mass $d$ and $t=rB/A<1$, compute $q=\lfloor S^2t\rfloor$ and $f=\lfloor qd/S\rfloor$. Then

$$0\le Std-f<1+d/S<2.$$

For link sum $w$ and candidate mass $v$, the integer approximation $J=Sw-vf$ exceeds the scaled exact score by an amount in $[0,2v)$ for $v>0$, and the error is zero for $v=0$. The comparison uses the filter only for $f<S$. For two candidates, $J_1-J_2>2v_1$ proves a strict win, and $J_1-J_2<-2v_2$ proves a strict loss. Equal masses allow direct comparison of links. All other cases use the original arbitrary-precision sign. Each $J$ has magnitude below $2^{126}$, and their difference fits a signed 128-bit integer. Crossings use exact products and arbitrary-precision endpoints. When $A=0$, there are no positive edges or candidate comparisons.

The [independent checker](validation/audit.py) tests the component bound on all four-vertex graphs with weights 0, 1 and 2, and the filter on signed comparisons including exact and near ties. It supplements the mathematical argument and the R implementation comparisons.

# Why the accelerated Seurat Louvain search preserves the exact path

[简体中文](PROOF.zh-CN.md) · [Polynomial bound](POLYNOMIAL.md) · [Source](../../MML/src/seurat_optimizer.h)

## Claim

Fix the graph, controls, input order, seed and tie rules of MML 9079. For Seurat Louvain algorithms 1 and 2, the accelerated path in 9080 returns the same ordered raw and final partitions, endpoint ownership, scores, recommendations and query results as the exact 9079 path with the same output options. This argument assumes sufficient resources for both calls. Execution counters and scheduling metadata describe the work actually performed.

We use the notation of the polynomial bound. At a visit to unit $u$, remove it temporarily. For group $c$, let $w_c$ be the total incident weight from $u$ to that group and $v_c$ the remaining group mass. Write $d_u$ for the mass of $u$. The choice maximizes

$$
s_c(r)=A w_c-rB d_u v_c.
$$

The empty option scores zero and wins all ties at zero. A positive tie favors the smaller group ID. At a right limit, a tie at the left endpoint is resolved first by the larger slope, then by the ordinary tie rule. Each start has its own entry and exit states in the Java-compatible random stream.

## 1. Recover exactly the part before the earliest change

Along one right-limit execution, the earliest future crossing seen so far can only decrease. Save a record whenever a visit strictly decreases it. Save the scan position **before** that visit, the consecutive stability count, the local call number and the position in a log of actual changes of group. Every earlier visit remains valid strictly beyond the new bound. If later visits reach the same bound, the earliest witness remains in the log.

When the next scan reaches the last bound with the same entry RNG state, truncate the suffix at that witness. The preceding record, if present, bounds the restored prefix. Include this bound in the new scan. Recompute the witness and all required later decisions. In particular, if the old bounds were 5 and then 3, the new suffix starting at 3 must still respect the earlier bound 5. An unbounded prefix has no such restriction. A different incoming RNG state, missing entry or invalid log causes a fresh start whenever the whole start cannot be reused.

A local call consumes one permutation at entry. Replaying a completed call consumes that same permutation, applies the logged label changes, and compacts IDs in the same order. In a partial call the log also reconstructs group masses, counts and the empty-group stack. A stay changes none of these quantities after reinsertion, including when a singleton pushes and immediately pops its ID. The stored position and stability count restore loop control. Induction through contractions, refinement calls and outer iterations therefore restores the state before the witness. The new execution constructs fresh certificates below.

## 2. Keep the exact point separate from both neighboring intervals

If a right-limit winner first disagrees with the ordinary tie rule at the starting point, save the cursor before that visit. The equality of all preceding decisions permits replay up to this cursor for the exact point. Otherwise the same start is valid at its left endpoint.

A result from the left can answer the exact right endpoint only when **every** visit binding at that endpoint retains its winner there, and the entry RNG agrees. Compare against the zero option as well as every group attaining the first crossing. A zero tie invalidates a positive incumbent. For a positive tie the incumbent must have smaller ID than each tied competitor. Combine these tests by conjunction. An inherited bound starts with no such certificate. When necessary the ordinary point evaluation supplies the result. A terminal closed point is also evaluated if it coincides with a crossing.

After each start, restore the correct exit RNG. Even when every starting partition is cached, compare their final affine objective values again, including crossings between starts. The earlier start wins an exact tie. The final-only cap rules follow the [9079 proof](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/blob/df6adf97fbeed82f116329a4c1114104c95b3df5/pending/9079/PROOF.md). The unchanged singleton procedure receives the same numbered labels. Consequently ties, sequential reassignment and the all-singleton convention are preserved.

## 3. Certify repeated stays before scanning the row

Let $h$ be a finite upper bound already imposed by the **preceding** decisions of this start, or the exact resolution for a point evaluation. Let $M$ be total mass and $K=2^{32}$. Set

$$
p=\lceil K h B M/A\rceil,\qquad b_u=\lfloor p d_u/K\rfloor .
$$

The filter is enabled only for a compact graph, a supported wide product, a local level of at least 32 units, and $p<K$. Without a finite bound it waits for one. The price decreases or stays constant within a scan. For the degree objective the factor $BM/A$ reduces to 1 on nonempty graphs. For the unit objective it is $Un$. No positive link can be certified on an empty graph.

Take the two largest link sums including a zero alternative, denoted $w_1,w_2$. If $w_1-w_2>b_u$, integrality gives $w_1-w_2>hB d_u M/A$. The leading group has strictly positive score and beats every competitor for every relevant $r\le h$, since $0\le v_c\le M$. An absent group begins at zero. Store the positive integer reserve $w_1-w_2-b_u$ for the assigned group.

Suppose a neighbor moves from $a$ to $b$ on an edge of weight $w$. If $b$ is the assigned group the margin cannot decrease. If $a$ is the assigned group the margin can lose at most $2w$. Otherwise it can lose at most $w$. Debit 0, $2w$ or $w$ respectively, truncating at zero. This pays for new competitors too. Changes in mass anywhere are already covered by $M$. A positive reserve proves the same unique winner still has a positive link, so the visit leaves labels and the empty stack unchanged. Adjacent certified visits can be counted together up to the original stability stop. A depleted reserve requires a new decision. All reserves are local to the current call. They are cleared on restoration. A bound supporting a skipped decision cannot be removed while retaining that decision, since truncation occurs before the visit that introduced that bound.

## 4. Preserve contraction, arithmetic and parallel ownership

A cached first contraction requires equality of the full ordered vector of group IDs on the same original graph. It reproduces the same coarse edge order, masses and labels. At a new coarse level of singleton supernodes, if $A w_{ij}\le r B d_i d_j$ for every edge at the current left endpoint, all candidates have nonpositive scores there and at every larger resolution. Each node immediately reclaims its own slot. The algorithm consumes the permutation, records a completed unchanged call and returns. This test is restricted to fresh singleton levels.

The compact coarse test uses the [9079 integer bound](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/blob/df6adf97fbeed82f116329a4c1114104c95b3df5/pending/9079/PROOF.md). Set $S=2^{63}$, $q=\lfloor S^2 rB/A\rfloor$ and $f_i=\lfloor qd_i/S\rfloor$. Then $f_i/S\le rBd_i/A$. Certify an edge only if $S w_{ij}\le f_i d_j$. This implies the exact nonpositive condition above. It suffices to check each undirected edge once. If any comparison is inconclusive, the original local procedure decides. The fast comparison requires $rB/A<1$ and $f_i<S$, so both sides are below $2^{126}$. Splitting $q$ at bit 63 evaluates $f_i$ without overflowing the intermediate product. The empty graph has no positive candidates.

Compact storage requires $T<2^{63}$. Each directed internal sum is at most $T$ and every group mass is at most $T$ or $n$. The reserve product is below $2^{95}$, and a double edge debit fits in 64 bits. Sums of squared masses and final score products use arbitrary precision. Unsupported cases retain exact comparisons. The movement log is bounded per cached start by $\max(1024,10n)$ changes, 4,096 completed calls and 2,048 decreasing bounds. Reaching a limit disables further log reuse for that entry. The running search still tracks exact crossings.

The queue divides the domain into disjoint intervals. Each interior cut belongs to the job on its right. Every job restarts at the original seed and applies the same point and right-limit rules. The owner of a final finite endpoint includes it. Joining in resolution order, identifying full label vectors and merging adjacent identical results yields the serial path. Only the initial cuts and work assignment depend on worker count.

The [tests](../../MML/tests/seurat-continuation.R) compare the enabled and disabled paths. The [cross-version validation](https://github.com/BioinfoCenterSYSMH/Modularity-Max-Cluster-Under-Louvain/blob/df6adf97fbeed82f116329a4c1114104c95b3df5/pending/9080/validation/zip-validation.json) also covers wide weights, restart changes, isolated points, refined levels and multiple workers. This is a mathematical argument with executable checks. The separate [reference bound](POLYNOMIAL.md) counts a simple enumeration strategy independently of the cache layout.

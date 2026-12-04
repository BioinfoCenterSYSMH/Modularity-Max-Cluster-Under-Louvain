# A sufficient certificate for the final partition of a contracted level

This is a paper proof with executable independent checks. It has no Lean formalization.

## Statement

Consider the native deterministic Simple engine at the singleton start of an actual contracted level, using its current units and original global total weighted degree (T>0). For distinct units put (b_{ij}(r)=w_{ij}-(r/T)d_i d_j). Here (w) is the inter-unit weight and (d_i) includes the internal weight carried from the preceding level. Let (I) be a finite parameter interval with endpoints (l,h), allowing a singleton interval. Form the connected components of pairs satisfying (b_{ij}(l)>0). For each such block (B), require

$$
 \sum_{i\in U,j\in B\setminus U} b_{ij}(h)>0
 \qquad(\varnothing\ne U\subsetneq B).
$$

If every block passes, the returned communities throughout (I) are exactly these blocks, projected onto the original cells in canonical first-appearance order.

## Proof

1. Each pair score is nonincreasing in (r). Every cross-block pair is nonpositive on (I). Every certified internal cut remains strictly positive throughout (I). Testing both actual endpoints conservatively also covers open intervals and point intervals.
2. At singleton start every unit and community belongs to a single block. Inductively, take the unit (U) about to move, expressed as a union of starting units. Remove it from its source as in 9062. When (U\subsetneq B), sum its insertion scores to the remaining communities of (B). Additivity gives the strictly positive cut in the hypothesis. At least one community has positive score and a real edge, so it is a legal candidate. Every outside candidate scores at most zero. The native winner stays inside. When U equals B, its source after removal is empty. Its source scores zero and wins any tie with an outside community. Contraction only joins within a block and preserves the pair-score sums. This proves the invariant through every visit and contraction, with the original global (T).
3. Suppose the terminal coarse partition still separates pieces of a block. At a fresh singleton start of that quotient, any proper piece has a positive cut to the rest and hence some strictly improving insertion. Such a layer cannot terminate unchanged. A move out of a singleton reduces the nonempty group count and Simple never moves into an unrelated empty slot. After a reduction the standard engine contracts again or uses an equivalent certified termination. Therefore termination with two or more surviving pieces of a block is impossible. Projection and canonical numbering now give the native final membership. The search can skip the moves while retaining all observable terminal intervals. The implementation disables incremental Q on this shortcut and uses the original exact scorer.

The claim allows different internal moves, tie winners and trajectories at different resolutions. It gives a single terminal result for the whole certified domain. It makes no assumption about two other domains having the same result.

## Verifying all cuts

For blocks of size 2–8 the code enumerates one side of each complement pair. Above eight, it constructs a spanning tree from strictly positive capacities at (h), preferring larger capacities. It sends the absolute weight of every negative pair down its unique tree path. If every tree edge has strictly positive unused capacity, any nontrivial cut crosses at least one such edge. The sum of negative weights crossing the cut is bounded by the load on its crossing tree edges, because each negative crossing pair crosses there at least once. The positive crossing capacity thus exceeds the negative crossing weight. A disconnected tree or zero slack returns inconclusive. Singleton blocks pass vacuously. The cap of 48 coarse units is a runtime policy. It has no role in the theorem.

## Boundary tests

Two connected vertices with one unit-weight edge tie at (r/T=1) for unit degrees. They merge immediately below the tie and stay separate at the tie. Replacing the strict internal inequality by a weak inequality gives a false certificate. The graph of positive pairs alone also fails: a long positive path can have a cut with a negative total when absent edges incur a volume penalty. The implementation tests actual weighted cuts after building the candidate blocks.

The standalone C++ harness includes the candidate header itself. The Python checker independently removes and reinserts units, rebuilds the graph after each level, and recomputes candidate scores using exact integer arithmetic. For each selected small-graph interval it checks every point at which two legal disjoint-set scores could cross and a representative within every intervening open interval. It also checks larger tree-routed blocks. See `independent.json`.

# Resolving a local separation failure

9066 retains the 9064 certificate, exact event search, source-first tie policy, global degree normalization and ordered composition. Both versions default to the original path. Set `MML_CERT_BLOCKS=1` to enable the experiment.

Suppose the inexpensive constant bound fails for a current unit U. Every eligible outside community D must contain a vertex v with at least one original edge to U. Otherwise D is absent from the deterministic Simple optimizer's candidate list. Define the affine function

    e_v(r) = T w(U,{v}) − r d(U)d_v.

Each e_t for an outside vertex t is a sum of nonpositive cross-component residuals. Thus for each adjacent v in D, the full outside community score satisfies S(U,D)=∑_{t∈D}e_t≤e_v. It suffices to compare the internal winner with the line for every adjacent outside vertex, retaining equality only when the internal winner is the source. Every such comparison also constrains the trace's next root. With no adjacent outside vertices, this test is vacuous.

If vertex v prevents certification, merge its entire block with the block of U and restart the proof from the input singleton state. Coarsening reduces the set of cross-block pairs, so the nonpositivity invariant persists. Each retry strictly decreases the number of blocks. No tentative output is emitted before all blocks certify. Oversized blocks, excessive work or too many retries use the unmodified 9062 search. Thus an inconclusive attempt changes performance only. The formal proof for contraction order, exact point semantics and combination appears in the 9064 certificate document. A conflict means the bound was inconclusive, which can include moves that the full optimizer would ultimately reject.

The implementation allows 64 units per local dense block, 24 conflict merges and five million extra exterior comparisons. It currently retries earlier certified blocks of the same original connected component after a merge. Both package versions retain the old engine for large blocks. The iteration implements exact, multiple-path enumeration in certified components at every eligible level, not a new global sparse engine.

On the complete Özel graph in [50000,128000], the 9062/9066/9066/9062 single-worker elapsed times were 1.91/1.00/1.00/1.88 seconds. All four original result tables agree, with 64 partitions and 64 segments. The two candidate runs each resolved two conflicts, reconstructed 41 nontrivial local blocks covering 180 active cells and made 21,696 local visits. The table hash is 4fd847ff30a0df3820c87fc51e8ec87363f0b0e6e5e9cfe9d54f492163f55305. In [0,1/8] and [350,350.02] the seven eligible original components hit the size limit. These timings cover the native call after the input RDS is loaded, including graph preparation and full R output. They do not measure global speedup. The 1000-cell full-domain tests at one and ten workers and 726 targeted interval tests also passed.

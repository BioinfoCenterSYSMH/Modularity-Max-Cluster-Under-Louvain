# Certified reuse of fixed-resolution decisions

[中文](README.zh-CN.md)

This standalone research prototype compares two known resolutions on the original graph. A cell may keep its previous winner even when candidate community volumes and a few neighbors have changed. The certificate measures the winner’s lead and the largest possible gain of each challenger. It uses exact integer arithmetic. The target performs a regular full decision whenever the certificate fails.

## Observed result

The test covered the first two sweeps of the largest Özel component, with 42,810 cells and 8,076,864 undirected edges. The common total degree came from the complete 44,256-cell graph. The two resolutions were 59.3066 and 59.3067. The first actual divergence occurred at decision 5,235 (one-based). The comparison below counts 80,385 subsequent decisions. All 85,620 decisions, ending memberships and community volumes agreed with the independent point trajectories in both directions.

- An all-or-nothing certificate for 64 visits with exact input equality skipped 14,400 decisions after divergence. Allowing volume changes within a single block-wide margin raised this to 14,464 in both directions.
- Applying the margin to individual rows within each block and maintaining sparse changes in neighbor weights skipped 73,438 decisions forward (91.36%) and 72,712 back (90.45%). The best-performing tested configuration included four leading rivals and a 512-bit membership filter. Only 96 and 72 complete, full-width, post-divergence blocks passed respectively. The other savings came from individual rows.
- MML 9062 itself opened its full candidate-selection routine 69,317 times forward and 69,319 times back after divergence. The observed certificate covers 62,378 and 61,654 of those calls, or **89.9895% and 88.9424%**. A whole-routine call can have very different costs. Coverage counts do not constitute a wall-clock acceleration.
- In the standalone harness, ordinary source and target replay averaged 0.4682 and 0.4564 seconds forward. Recording a certificate took 0.6882 seconds and using it took 0.1069 seconds. Reverse values were 0.4602 and 0.4641 versus 0.7083 and 0.1085 seconds. Target replay alone took about 4.27× less time. Charging preparation to the same two queries reduced combined time by **14.0% forward and 11.6% back**. Graph loading, construction, and allocation of the top-level buffers were outside these local clocks. Core per-row certificate fields used 39,727,680 bytes before container capacities, transient state and sparse difference maps. The 9062 full-range runtime remains unmeasured in this experiment.
- The harness knows both fixed query resolutions in advance. Reference source trajectories train the certificate using target-resolution scores. A target oracle is loaded for evaluation and locating the first fork. Its labels and decision sequence never choose a cache hit or a winner. The measured replay can start with a fresh target state. Neither unvisited resolutions nor open-sided endpoint behavior are certified by this fixed-query experiment.
- Four fresh comparisons alternated directions on one physical core, with both methods run twice per direction. The exact full-range enumerator remains unchanged. Aggregate measurements are in `aggregate.json`.

## Why the certificate works

Write the positive target resolution as p/q (p can also be zero), and use T for the original global total degree. For the focal cell of degree d, candidate c has source-state score

    S(c) = q T L(c) − p d V(c).

Here L is its edge weight into c. V is the community volume with the focal cell removed. The target state differs by ΔL(c) and ΔV(c). The same recorded move updates both states by the same amount if the focal cell still has the recorded source. Consequently its global volume differences remain correct. Changes in the labels of neighboring cells are maintained as signed changes to L. One can prove that the source winner g still wins over a recorded rival c by comparing

    S(g) − S(c)  with  q T [ΔL(c) − ΔL(g)] + p d [ΔV(g) − ΔV(c)].

Strictly greater certifies g. Equality uses the exact point rule, retaining the source first, then choosing the smaller numerical community slot. A missing winner, changed source, or an unsupported comparison leads to reevaluation.

Every original candidate is inserted into a membership filter. A negative lookup certifies absence. False positives enlarge the conservative volume bound. Let M bound every ΔL(c) above and m bound ΔV(c) below for every original candidate. The quantity qT(M−ΔL(g))+pd(ΔV(g)−m) bounds the adverse change in any original score gap. Compare this bound to the runner-up, then the four recorded leading challengers individually, with a conservative bound for the remaining tail. A previously absent candidate had no incident weight in the source state. Its target score is at most qTM because its non-source volume is nonnegative. The implementation checks that a perturbed winner beats this upper bound, or reevaluates. These conditions use all eligible target candidates, including candidates newly created by a differing neighboring assignment. Induction over the prescribed visits establishes agreement for the target point. This argument uses both the original global degrees and global T.

At a strict inequality a sufficiently small perturbation in resolution preserves that inequality, but tied scores at a point can change winner immediately to one side. This prototype handles the fixed point. A later parameterized implementation must certify every required endpoint and side independently and intersect with its upstream reachability domains.

## Reproduce on a synthetic graph

Use little-endian hardware, a C++17 compiler with unsigned `__int128`, Boost.Multiprecision headers, and Python 3.

```sh
g++ -std=c++17 -O3 margin.cpp -o margin
python toy.py ./margin
python check_certificate.py
```

The toy program creates a symmetric, positively weighted, loop-free graph on 101 vertices in a temporary directory. Its independent Python integer optimizer produces both two-sweep trajectories. It checks all 202 decisions in each direction. No donor data or research trajectories are distributed. The separate stress test checks arbitrary source/target states on small symmetric graphs, changing volumes, newly eligible communities and exact ties.

The executable accepts a graph, two numerators over the fixed denominator 10,000, two oracle move files, an output CSV, a mode string and the common global degree sum. The graph starts with little-endian 32-bit n,m and weight-table length, followed by unsigned 128-bit weights, m zero-based 32-bit first endpoints, m second endpoints, and one zero-based byte weight code per edge. Each edge is stored once. The supported input limits are checked. Supply valid simple undirected graphs and consistent global degrees. An oracle record consists of four zero-based 32-bit integers giving sweep, visited node, source slot and winner, only for actual moves. Mode 0 runs the exact block control; mode 1 relaxes the block volume test; mode 5 runs the row certificate. The executable compares both complete action arrays against the supplied oracles and also checks the target’s final groups and volumes against independent full replay. This code is a diagnostic rather than an installable R package.

import SeuratIntervals
import ArithmeticBound

/-!
# Exact resolution sets for Simple Louvain

The generic interval scanner records rational singletons, open intervals and
an open final ray. We apply it to the local-score Simple Louvain plan. A
partition may label several separate rows. Membership in its resolution set
means that at least one of those rows contains the given real resolution.
-/

namespace Louvain
open SeuratIntervals
variable {n k : ℕ}

private theorem enoughForRows (G : Graph n) :
    (Plan.above (Plan.roots G.form) 0).card < Metered.outer G := by
  exact Nat.lt_succ_of_le ((Finset.card_filter_le _ _).trans
    ((Finset.card_le_card G.roots_covered).trans G.breakSet_card))

/-- Local gains and full objective differences produce identical labelled cells. -/
theorem sameLocalRows (G : Graph n) (fuel : ℕ) (x : ℚ) :
    scan G.form (G.levels id) fuel x = scan id (G.localLevels id) fuel x := by
  have hs := G.levels_sync id (fun _ => rfl)
  induction fuel generalizing x with
  | zero => rfl
  | succ fuel ih =>
    simp only [scan, hs.rightTrace, hs.rationalRun, ih]

/-- One finite table stores the resolution sets of all partitions. -/
def simpleRows (S : SNN n k) : Table (Part n) :=
  table id (S.graph.localLevels id) (Metered.outer S.graph)

theorem simpleRowsBound (S : SNN n k) :
    (simpleRows S).length ≤ 2 * Metered.outer S.graph :=
  table_length_le _ _ _

/-- Every nonnegative real resolution matches exactly one row. -/
theorem simpleUniqueAt (S : SNN n k) (hk : 0 < k) (r : ℝ) (hr : 0 ≤ r)
    (p : Part n) (h : S.RawReturns r id p) :
    matchesAt (simpleRows S) r = [p] := by
  have hm := table_matches S.graph.form (S.graph.levels id) _ (enoughForRows S.graph) r
  unfold table at hm
  rw [sameLocalRows, if_pos hr] at hm
  apply hm.trans
  exact congrArg (fun v => [v]) ((S.graph.levels_returns r id).unique S.graph
    ((S.returns_iff hk (fun _ => rfl)).mpr h))

theorem simpleResolutionExact (S : SNN n k) (hk : 0 < k) (r : ℝ) (p : Part n) :
    Covers (simpleRows S) r p ↔ 0 ≤ r ∧ S.RawReturns r id p := by
  have h := table_exact S.graph.form (S.graph.levels id) _ (enoughForRows S.graph) r p
  unfold table at h
  rw [sameLocalRows] at h
  apply h.trans
  apply and_congr_right
  intro _
  apply Iff.trans _ (S.returns_iff hk (u := id) (fun _ => rfl))
  constructor
  · intro he
    rw [← he]
    exact S.graph.levels_returns r id
  · intro hret
    exact (S.graph.levels_returns r id).unique S.graph hret

/-- R(P) is exactly the set of resolutions yielding P on the original Jaccard graph. -/
theorem localResolutionSetExact (S : SNN n k) (hk : 0 < k) (p : Part n) :
    {r : ℝ | Covers (simpleRows S) r p} =
      {r : ℝ | 0 ≤ r ∧ S.RawReturns r id p} := by
  ext r
  exact simpleResolutionExact S hk r p

/-- Nonempty resolution sets correspond exactly to the original enumeration. -/
theorem sameOutputs (S : SNN n k) (hk : 0 < k) (p : Part n) :
    p ∈ S.graph.localOutputs ↔ ∃ r : ℝ, Covers (simpleRows S) r p := by
  simp only [simpleResolutionExact S hk, S.louvain_enumeration_exact hk]

/-- The nonempty resolution sets partition the nonnegative real line. -/
theorem simpleIndexedCover (S : SNN n k) (hk : 0 < k) (r : ℝ) :
    (∃! p : Part n, p ∈ S.graph.localOutputs ∧ Covers (simpleRows S) r p) ↔ 0 ≤ r := by
  constructor
  · rintro ⟨p, ⟨_, h⟩, _⟩
    exact ((simpleResolutionExact S hk r p).mp h).1
  · intro hr
    obtain ⟨p, hp, uniq⟩ := S.raw_total_unique hk r
    have h := (simpleResolutionExact S hk r p).mpr ⟨hr, hp⟩
    exact ⟨p, ⟨(sameOutputs S hk p).mpr ⟨r, h⟩, h⟩,
      fun q hq => uniq q ((simpleResolutionExact S hk r q).mp hq.2).2⟩

private theorem coveredLabel (rows : Table (Part n)) (r : ℝ) (p : Part n)
    (h : Covers rows r p) : p ∈ rows.map Prod.snd := by
  unfold Covers matchesAt at h
  induction rows with
  | nil => simp [select] at h
  | cons pair xs ih =>
    obtain ⟨cell, label⟩ := pair
    simp only [List.map_cons, List.mem_cons]
    rw [select] at h
    split at h
    · exact (List.mem_cons.mp h).imp_right ih
    · exact Or.inr (ih h)

/-- Each distinct output needs at least one row of the shared table. -/
theorem simplePartitionsLeRows (S : SNN n k) (hk : 0 < k) :
    S.graph.localOutputs.card ≤ (simpleRows S).length := by
  have h : S.graph.localOutputs ⊆ ((simpleRows S).map Prod.snd).toFinset := by
    intro p hp
    obtain ⟨r, hr⟩ := (sameOutputs S hk p).mp hp
    exact List.mem_toFinset.mpr (coveredLabel _ r p hr)
  exact (Finset.card_le_card h).trans (by
    simpa only [List.length_map] using List.toFinset_card_le ((simpleRows S).map Prod.snd))

/-- For fixed k, one bound covers all partitions and all interval and point records. -/
theorem simpleCountsBound (hk : 0 < k) :
    ∃ C : ℕ, ∀ n (S : SNN n k), 0 < n →
      S.graph.localOutputs.card ≤ (simpleRows S).length ∧ (simpleRows S).length ≤ C * n^6 := by
  have t : Metered.Bound 2 (fun _ (S : SNN _ k) => S.graph.total) := by
    refine ⟨SNN.scale k, fun m S => (S.total_le hk).trans ?_⟩
    nlinarith [Nat.zero_le (SNN.scale k * m)]
  have j : Metered.Bound 6 (fun _ (S : SNN _ k) => Metered.outer S.graph) :=
    (((t.scale 2).addConst 1).times (((t.times t).scale 2).addConst 1)).addConst 1
  obtain ⟨c, hc⟩ := j.scale 2
  refine ⟨c * 2^6, fun m S hm =>
    ⟨simplePartitionsLeRows S hk, (simpleRowsBound S).trans ((hc m S).trans ?_)⟩⟩
  have h : m + 1 ≤ 2 * m := by omega
  simpa only [Nat.mul_pow, Nat.mul_assoc] using Nat.mul_le_mul_left c (Nat.pow_le_pow_left h 6)

end Louvain

#print axioms Louvain.sameLocalRows
#print axioms Louvain.simpleRowsBound
#print axioms Louvain.simpleUniqueAt
#print axioms Louvain.simpleResolutionExact
#print axioms Louvain.localResolutionSetExact
#print axioms Louvain.sameOutputs
#print axioms Louvain.simpleIndexedCover
#print axioms Louvain.simplePartitionsLeRows
#print axioms Louvain.simpleCountsBound

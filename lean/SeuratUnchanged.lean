import MassFlow

namespace Louvain.MassFlow

/-- Label compaction preserves the two score coefficients, hence the rank. -/
theorem compact_rank {n : ℕ} (G : Weighted n) (r : ℝ) (p : Part n) :
    G.rank r (SeuratExact.compact p) = G.rank r p := by
  have he : G.code (SeuratExact.compact p) = G.code p := by
    apply Prod.ext <;> apply Fin.ext <;>
      simp only [Weighted.code, Graph.inside, SeuratExact.compact_same]
  simp only [Weighted.rank, Weighted.score, he]

private theorem localVisit_unchanged {n : ℕ} (G : Weighted n) (u : Part n)
    (a : Fin n) (state : LocalState n) (r : ℝ) :
    let z := (localVisit G u a state).run (G.atReal r)
    z.changed = false → z = state := by
  cases hf : prepareFree u a state with
  | nil => simp [localVisit, hf, Plan.run]
  | cons empty tail =>
    by_cases he : empty ∈ remaining u state.part a
    · simp [localVisit, hf, he, Plan.run]
    simp only [localVisit, hf, if_neg he, Plan.run_bind]
    split <;> simp [Plan.run]

private theorem orderedVisit_unchanged {n : ℕ} (G : Weighted n) (u : Part n)
    (order : List (Fin n)) (cursor : ℕ) (state : LocalState n) (r : ℝ) :
    let z := (orderedVisit G u order cursor state).run (G.atReal r)
    z.changed = false → z = state := by
  unfold orderedVisit
  split
  · simp [Plan.run]
  · exact localVisit_unchanged G u _ state r

private theorem localLoop_unchanged {n : ℕ} (G : Weighted n) (u : Part n)
    (order : List (Fin n)) (fuel cursor stable : ℕ) (state : LocalState n) (r : ℝ) :
    let z := (localLoop G u order fuel cursor stable state).run (G.atReal r)
    z.changed = false → z = state := by
  induction fuel generalizing cursor stable state with
  | zero => exact fun _ => rfl
  | succ fuel ih =>
    by_cases stop : order.length ≤ stable
    · simp [localLoop, stop, Plan.run]
    simp only [localLoop, if_neg stop, Plan.run_bind]
    intro unchanged
    have he := ih _ _ _ unchanged
    exact he.trans (orderedVisit_unchanged G u order cursor state r
      ((congrArg LocalState.changed he).symm.trans unchanged))

/-- When a local phase reports no move, all visits preserved the full state.
Only the final ID compaction can change the labels. -/
theorem unchanged_rank {n : ℕ} {State : Type} (G : Weighted n)
    (rng : SeuratExact.OrderSource State n) (u p : Part n) (s : State) (r : ℝ) :
    let z := (localPhase G rng u p s).run (G.atReal r)
    z.1.2 = false → G.rank r z.1.1 = G.rank r p := by
  cases h : rng.next s (SeuratExact.representatives u) with
  | mk order next =>
    simp only [localPhase, h, Plan.run_bind, Plan.run]
    intro unchanged
    rw [localLoop_unchanged G u order _ _ _ _ r unchanged, compact_rank]

end Louvain.MassFlow

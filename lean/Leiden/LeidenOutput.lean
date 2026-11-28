import LeidenFlow

namespace Louvain.Leiden

variable {n : ℕ} {σ β : Type} [DecidableEq β]

/-- Filtering the image of the complete raw path is sound and complete
for any fixed, resolution-independent postprocessing and admission rule.
The rule can express an inclusive cluster cap on the final memberships. -/
theorem leiden_output_exact (A : Support n) (ord : Order σ n)
    (initial : Part n) (seed : σ) (iters : ℕ) (post : Part n → β)
    (eligible : β → Prop) [DecidablePred eligible] (y : β) :
    y ∈ ((enumerate A ord initial seed iters).image post).filter eligible ↔
      eligible y ∧ ∃ r : ℝ, 0 ≤ r ∧
        post (atResolution A ord initial seed iters r) = y := by
  rw [Finset.mem_filter, Finset.mem_image]
  constructor
  · rintro ⟨⟨p, hp, hpy⟩, hy⟩
    obtain ⟨r, hr, hpr⟩ := (leiden_enumeration_exact A ord initial p seed iters).mp hp
    exact ⟨hy, r, hr, hpr ▸ hpy⟩
  · rintro ⟨hy, r, hr, hry⟩
    refine ⟨⟨atResolution A ord initial seed iters r, ?_, hry⟩, hy⟩
    exact (leiden_enumeration_exact A ord initial _ seed iters).mpr ⟨r, hr, rfl⟩

#print axioms leiden_output_exact

end Louvain.Leiden

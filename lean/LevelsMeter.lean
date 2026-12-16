import Amortized
namespace Louvain.MassFlow
open MassRoots
open SeuratExact (OrderSource)
variable {n : ℕ} {State : Type} (G : Weighted n)
  (rng : OrderSource State n) (refine : Bool) (r : ℝ) (hr : 0 ≤ r)
private theorem sum_refine {a b d p q t x y z : ℕ}
    (h1 : a+p ≤ x + y) (h2 : b+q ≤ p+t) (h3 : d + z ≤ q + y) :
    a + (b + (d+0)) + z ≤ x + (t+2*y) := by omega

include hr

/-- Ranks are measured on the original cells across every level. Pay
for at most two local phases per level. If a child reports no move,
the objective rank is unchanged even if its labels have been compacted. -/
theorem tree_cost (fuel : ℕ) (u p : Part n) (s : State)
    (hp : Graph.respects u p) (hb : ∀ a, (p a).val < Graph.count u) :
    let plan := multilevel G rng refine fuel u p s
    let z := plan.run (G.atReal r)
    (menuEntries G (G.atReal r) plan + credit G r z.1.1 ≤
       credit G r p + fuel * (2 * overhead G)) ∧
    (z.1.2 = false → credit G r z.1.1 = credit G r p) := by
  induction fuel generalizing u p s with
  | zero => simp [multilevel,menuEntries,Plan.run]
  | succ fuel ih =>
    by_cases done : Graph.count u ≤ 1
    · simp [multilevel,done,menuEntries,Plan.run]
    have cost := phase_cost G rng u p s r hr hp
    have stable := unchanged_rank G rng u p s r
    have valid := local_phase_preserves_units G rng u p s r hp hb
    have range := local_phase_compacted G rng u p s r
    cases hl : (localPhase G rng u p s).run (G.atReal r) with
    | mk pair t =>
      obtain ⟨moved,did⟩ := pair
      simp only [hl] at cost stable valid range
      have same : did = false → credit G r moved = credit G r p := by
        intro e
        unfold credit
        rw [stable e]
      simp only [multilevel,if_neg done,menuEntries_bind,Plan.run_bind,hl,Nat.succ_mul fuel]
      by_cases less : Graph.count moved < Graph.count u
      · simp only [if_pos less,menuEntries_bind,Plan.run_bind]
        have child := ih moved moved t (Graph.respects_self moved) range
        have childok := multilevel_preserves_level_input G rng refine r fuel moved moved t
          (Graph.respects_self moved) range
        cases hc : (multilevel G rng refine fuel moved moved t).run (G.atReal r) with
        | mk pair2 next =>
          obtain ⟨coarse,didCoarse⟩ := pair2
          simp only [hc] at child childok ⊢
          have c := child.1
          cases didCoarse with
          | false =>
            have eq := child.2 rfl
            simp only [Bool.false_eq_true,if_false,menuEntries,Plan.run]
            exact ⟨by omega, same⟩
          | true =>
            by_cases needed : refine = true
            · have respects : Graph.respects u coarse :=
                fun a b eq => childok.1 a b (valid a b eq)
              have last := phase_cost G rng u coarse next r hr respects
              dsimp only at last
              simp only [if_true,if_pos needed,menuEntries_bind,Plan.run_bind,menuEntries,Plan.run]
              constructor
              · exact sum_refine cost c last
              · simp
            · simp only [if_true,if_neg needed,menuEntries,Plan.run]
              constructor
              · omega
              · simp
      · simp only [if_neg less,menuEntries,Plan.run]
        exact ⟨by omega,same⟩

def passBound := (n+G.total)*(G.budget*(2*n+2)) + n*(2*overhead G)

theorem pass_cost (p : Part n) (s : State) :
    menuEntries G (G.atReal r) (multilevel G rng refine n id p s) ≤ passBound G := by
  have hc := (tree_cost G rng refine r hr n id p s
    (singleton_input_valid p).1 (singleton_input_valid p).2).1
  have rankBound : G.rank r p ≤ G.budget := by
    rw [G.budget_eq]
    exact (Finset.card_filter_le _ _).trans_eq Finset.card_univ
  have h : credit G r p ≤ (n+G.total)*(G.budget*(2*n+2)) :=
    Nat.mul_le_mul_left _ (Nat.mul_le_mul_right _ rankBound)
  unfold passBound
  omega

theorem iteration_cost (count : ℕ) (p : Part n) (s : State) :
    menuEntries G (G.atReal r) (iterations G rng refine count p s) ≤ count * passBound G := by
  induction count generalizing p s with
  | zero => simp [iterations,menuEntries]
  | succ count ih =>
    have cost := pass_cost G rng refine r hr p s
    simp only [iterations,menuEntries_bind,Nat.succ_mul]
    rcases (multilevel G rng refine n id p s).run (G.atReal r) with ⟨⟨part,changed⟩,next⟩
    have h := ih part next
    cases changed <;> simp only [if_true, Bool.false_eq_true, if_false, menuEntries] <;> omega

theorem starts_cost (i s : ℕ) (seed : State) (prior : Option (Part n)) :
    menuEntries G (G.atReal r) (restarts G rng refine i s seed prior) ≤
       s * (2+i*passBound G) := by
  induction s generalizing seed prior with
  | zero => simp [restarts,menuEntries]
  | succ s ih =>
    have cost := iteration_cost G rng refine r hr i id seed
    simp only [restarts,menuEntries_bind,Nat.succ_mul]
    rcases (iterations G rng refine i id seed).run (G.atReal r) with ⟨trial,next⟩
    cases prior with
    | none =>
      have tail := ih next (some trial)
      simp only
      omega
    | some incumbent =>
      let w := if G.atReal r (incumbentMenu G incumbent trial) = 0 then incumbent else trial
      have tail := ih next (some w)
      have pair : (incumbentMenu G incumbent trial).options.card = 2 := by simp [incumbentMenu]
      simp only [menuEntries,pair]
      change _ + (2 + menuEntries G (G.atReal r) (restarts G rng refine i s next (some w))) ≤ _
      omega

end Louvain.MassFlow

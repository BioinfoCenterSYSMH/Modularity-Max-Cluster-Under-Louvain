import LevelsMeter
import SeuratSimplify
import SeuratIntervals

namespace Louvain.MassFlow
open MassRoots SeuratBounds
open SeuratExact (OrderSource)
variable {n k : ℕ} {State α : Type}

/-- A deterministic postprocessor has no additional resolution comparisons.
We count candidate-score entries only, not the running time of the function. -/
def afterPlan (G : Weighted n) (rng : OrderSource State n) (seed : State)
    (refine : Bool) (S I : ℕ) (f : Part n → α) : Plan G.Code α :=
  (exactPlan G rng seed refine S I).bind fun x => .done (f x)

theorem after_start_bound (G : Weighted n) (rng : OrderSource State n) (seed : State)
    (refine : Bool) (S I : ℕ) (f : Part n → α) (r : ℝ) (hr : 0 ≤ r) :
    menuEntries G (G.atReal r) (afterPlan G rng seed refine S I f) ≤
    S * (2 + I * passBound G) := by
  simpa only [afterPlan,exactPlan,menuEntries_bind,menuEntries,Nat.add_zero] using
    starts_cost G rng refine r hr I S seed none

/-- Counts the actual menu entries at the adaptive boundary scans. A clipping
operation evaluates its finite endpoint once more. -/
def work (G : Weighted n) (rng : OrderSource State n) (seed : State)
    (refine : Bool) (S I : ℕ) (f : Part n → α) (clip : Bool) : ℕ :=
  let p := afterPlan G rng seed refine S I f
  scanEntries G p (attemptBudget G) 0 +
    if clip then menuEntries G (fun m => pointQ G.form m 1) p else 0

theorem actual_bound (G : Weighted n) (rng : OrderSource State n) (seed : State)
    (refine : Bool) (S I : ℕ) (f : Part n → α) (clip : Bool) :
    work G rng seed refine S I f clip ≤ (if clip then 2 else 1) * scanBound G S I := by
  let p := afterPlan G rng seed refine S I f
  let b := S * (2+I*passBound G)
  have bound : scanEntries G p (attemptBudget G) 0 ≤ 2*b*attemptBudget G :=
    enumeration_entries_le G p b (after_start_bound G rng seed refine S I f)
  have endpoint : menuEntries G (fun m => pointQ G.form m 1) p ≤ b := by
    simpa only [pointQ_eq, Weighted.atReal] using
      (after_start_bound G rng seed refine S I f (↑(1 : ℚ)) (by norm_num))
  have pos : 1 ≤ attemptBudget G := by unfold attemptBudget; omega
  have hb : b ≤ 2*b*attemptBudget G := by
    have h := Nat.mul_le_mul_left (2*b) pos
    rw [Nat.mul_one] at h
    omega
  change scanEntries G p (attemptBudget G) 0 +
    (if clip then menuEntries G (fun m => pointQ G.form m 1) p else 0) ≤
    (if clip then 2 else 1) * (2*b*attemptBudget G)
  cases clip <;> simp only [Bool.false_eq_true, if_false, if_true] <;> omega

variable (rng : OrderSource State n) (seed : State) (refine : Bool) (S I : ℕ) (f : Part n → α)

theorem entries_degree_n15 (g : SNN n k) (hk : 0 < k) (hn : 1 ≤ n) (hI : 1 ≤ I) :
    work (Weighted.degree g.graph) rng seed refine S I f false ≤
      96 * (S * I * coeff (SNN.scale k) (SNN.scale k) (SNN.scale k) * n^15) := by
  have h := actual_bound (Weighted.degree g.graph) rng seed refine S I f false
  simp only [Bool.false_eq_true, if_false, one_mul] at h
  exact h.trans (snn_degree_dense g S I hk hn hI)

theorem entries_unit_n11 (g : SNN n k) (hk : 0 < k) (hn : 1 ≤ n) (hI : 1 ≤ I) :
    work (Weighted.unitMass g.graph (SNN.scale k)) rng seed refine S I f true ≤
      192 * (S * I * coeff (SNN.scale k) (SNN.scale k) 1 * n^11) := by
  have h := actual_bound (Weighted.unitMass g.graph (SNN.scale k)) rng seed refine S I f true
  have p := snn_unit_dense g (SNN.scale k) S I hk hn hI
  simp only [if_true] at h
  exact h.trans ((Nat.mul_le_mul_left 2 p).trans_eq (by ring))

theorem entries_degree_n8 {D : ℕ} (g : Graph n) (hn : 1 ≤ n) (hI : 1 ≤ I)
    (hT : g.total ≤ D*n) :
    work (Weighted.degree g) rng seed refine S I f false ≤
      96 * (S * I * coeff D D D * n^8) := by
  have h := actual_bound (Weighted.degree g) rng seed refine S I f false
  simp only [Bool.false_eq_true, if_false, one_mul] at h
  exact h.trans (degree_sparse g S I hn hI hT)

theorem entries_unit_n8 {D : ℕ} (g : Graph n) (U : ℕ)
    (hn : 1 ≤ n) (hI : 1 ≤ I) (hT : g.total ≤ D*n) :
    work (Weighted.unitMass g U) rng seed refine S I f true ≤
      192 * (S * I * coeff D D 1 * n^8) := by
  have h := actual_bound (Weighted.unitMass g U) rng seed refine S I f true
  have p := unit_sparse g U S I hn hI hT
  simp only [if_true] at h
  exact h.trans ((Nat.mul_le_mul_left 2 p).trans_eq (by ring))

#print axioms entries_degree_n15
#print axioms entries_unit_n11
#print axioms entries_degree_n8
#print axioms entries_unit_n8

end Louvain.MassFlow

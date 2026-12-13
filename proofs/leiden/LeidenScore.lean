import Graph

namespace Louvain.Leiden
open Finset
open scoped BigOperators

/-- Directed unit arcs, including possible loops. A symmetric SNN contributes
one arc for each nonzero matrix position in the Seurat/leidenbase adapter. -/
abbrev Support (n : ℕ) := Fin n → Fin n → Bool

variable {n : ℕ} (A : Support n)
def w (i j : Fin n) : ℕ := if A i j then 1 else 0
def outdeg (i : Fin n) := ∑ j, w A i j
def indeg (i : Fin n) := ∑ j, w A j i
def mass := ∑ i, outdeg A i
def observed (p : Part n) := Graph.inside p (w A)
def penalty (p : Part n) := Graph.inside p (fun i j => outdeg A i * indeg A j)

theorem mass_le : mass A ≤ n*n := by
  calc mass A ≤ ∑ _ : Fin n, ∑ _ : Fin n, (1 : ℕ) := by
         apply sum_le_sum; intro i _; apply sum_le_sum; intro j _; cases e : A i j <;> simp [w,e]
       _ = _ := by simp

theorem observed_le (p : Part n) : observed A p ≤ mass A := Graph.inside_le _ _

theorem penalty_le (p : Part n) : penalty A p ≤ mass A * mass A := by
  have h : (∑ j, indeg A j) = mass A := by
    unfold indeg mass outdeg; exact sum_comm
  apply (Graph.inside_le p _).trans_eq
  simp only [← mul_sum, ← sum_mul, h, mass]

/-- Stabilizing dual-to-native arithmetic comparisons. Candidate quality is
I - r D/M. Multiplying by M avoids divisions; the local-move fallback adds
10 binary64 epsilons before that multiplication. -/
def tolerance : ℚ := 10 / 2^52
abbrev Code (n : ℕ) := Fin (n*n+1) × Fin ((n*n)*(n*n)+1) × Bool
def code (p : Part n) (fallback : Bool) : Code n :=
  (⟨_, Nat.lt_succ_of_le ((observed_le A p).trans (mass_le A))⟩,
   ⟨_, Nat.lt_succ_of_le ((penalty_le A p).trans (Nat.mul_le_mul (mass_le A) (mass_le A)))⟩,
   fallback)
def form (i : Code n) : Form :=
  ⟨(mass A : ℚ) * (i.1.val + if i.2.2 then tolerance else 0), i.2.1.val⟩

noncomputable def score (p : Part n) (r : ℝ) : ℝ :=
  (mass A : ℝ) * observed A p - r * penalty A p

theorem eval_code (p : Part n) (b : Bool) (r : ℝ) :
    (form A (code A p b)).v r =
      score A p r + if b then (mass A : ℝ) * (tolerance : ℝ) else 0 := by
  cases b
  · simp [form, code, score, Form.v]
  · simp [form, code, score, Form.v]; ring

/-- Quotienting by any block assignment preserves the lifted internal weight;
this identity applies to adjacency and to the out-degree / in-degree product. -/
def aggregated (u : Part n) (h : Fin n → Fin n → ℕ) (i j : Fin n) :=
  ∑ x, ∑ y, if u x = i ∧ u y = j then h x y else 0

theorem inside_aggregate (u p : Part n) (h : Fin n → Fin n → ℕ) :
    Graph.inside p (aggregated u h) = Graph.inside (p ∘ u) h := by
  classical
  unfold Graph.inside aggregated
  calc
    _ = ∑ i, ∑ j, ∑ x, ∑ y, if u x = i ∧ u y = j ∧ p i = p j then h x y else 0 := by
      apply sum_congr rfl; intro i _; apply sum_congr rfl; intro j _
      by_cases e : p i = p j
      · simp [e]
      · simp [e]
    _ = ∑ x, ∑ y, ∑ i, ∑ j, if u x = i ∧ u y = j ∧ p i = p j then h x y else 0 := by
      conv_lhs => enter [2,i]; rw [sum_comm]
      rw [sum_comm]
      apply sum_congr rfl; intro x _
      conv_lhs => enter [2,i]; rw [sum_comm]
      rw [sum_comm]
    _ = _ := by
      apply sum_congr rfl; intro x _; apply sum_congr rfl; intro y _
      simp [Finset.sum_ite_irrel, ite_and, ← Finset.sum_ite_eq', Function.comp_def]

end Louvain.Leiden

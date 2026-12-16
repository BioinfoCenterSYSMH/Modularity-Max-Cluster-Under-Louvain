import JaccardProgram

namespace Louvain.Metered.AutoProjection
open Finset
open scoped BigOperators

/-- Overlap codes describe a bounded weight alphabet. The input need not be the
    intersection matrix of any underlying nearest-neighbour lists. -/
structure Encoded (n K : ℕ) where
  k : ℕ
  pos : 0 < k
  capped : k ≤ K
  code : Fin n → Fin n → ℕ
  bounded : ∀ i j, code i j ≤ k
  symmetric : ∀ i j, code i j = code j i
  diagonal : ∀ i, code i i = 0

namespace Encoded
variable {n K : ℕ} (S : Encoded n K)

def scale (K : ℕ) := (2*K).factorial
def denominator (i j : Fin n) := 2*S.k-S.code i j
def weight (i j : Fin n) := S.code i j * (scale K / S.denominator i j)
def graph : Graph n where
  weight := S.weight
  symm i j := by simp only [weight,denominator,S.symmetric i j]
  loopless i := by simp [weight,S.diagonal]

theorem denom_dvd (i j : Fin n) : S.denominator i j ∣ scale K := by
  have a := S.bounded i j
  have b := S.capped
  have c := S.pos
  apply Nat.dvd_factorial <;> unfold denominator <;> omega

/-- One common scaling factor turns each mathematical Jaccard fraction into
    the exact natural number stored in the model graph. -/
theorem scaling (i j : Fin n) :
    (S.weight i j : ℚ) = scale K * ((S.code i j : ℚ) / (S.denominator i j : ℚ)) := by
  have a := S.bounded i j
  have b := S.pos
  have pos : 0 < S.denominator i j := by unfold denominator; omega
  have h := Nat.div_mul_cancel (S.denom_dvd i j)
  have hq : ((scale K / S.denominator i j : ℕ) : ℚ) * (S.denominator i j : ℚ) = scale K := by
    exact_mod_cast h
  rw [mul_div_assoc', eq_div_iff (by exact_mod_cast pos.ne' : (S.denominator i j : ℚ) ≠ 0)]
  unfold weight
  push_cast
  rw [mul_assoc, hq, mul_comm]

theorem weight_le (i j : Fin n) : S.weight i j ≤ scale K := by
  have a := S.bounded i j
  calc
    _ ≤ S.denominator i j * (scale K / S.denominator i j) :=
      Nat.mul_le_mul_right _ (by unfold denominator; omega)
    _ = _ := Nat.mul_div_cancel' (S.denom_dvd i j)

theorem total_le : S.graph.total ≤ n * (n * scale K) := by
  calc
    _ ≤ ∑ _i : Fin n, ∑ _j : Fin n, scale K := by
      apply sum_le_sum; intro i _; apply sum_le_sum; intro j _; exact S.weight_le i j
    _ = _ := by simp
end Encoded

abbrev Family (k : ℕ) := (n : ℕ) → Encoded n k → ℕ

def Bound {k : ℕ} (d : ℕ) (f : Family k) :=
  ∃ C : ℕ, ∀ n (S : Encoded n k), f n S ≤ C*(n+1)^d

namespace Bound
variable {k a b : ℕ} {f g : Family k}
theorem constant (c : ℕ) : Bound (k:=k) 0 (fun _ _ => c) :=
  ⟨c,fun _ _ => by simp⟩
theorem size : Bound (k:=k) 1 (fun n _ => n+1) := ⟨1,fun _ _ => by simp⟩
theorem mono (h : Bound a g) (le : ∀ n (S : Encoded n k), f n S ≤ g n S) : Bound a f := by
  obtain ⟨C,hC⟩ := h; exact ⟨C,fun n S => (le n S).trans (hC n S)⟩
theorem up (h : Bound a f) (hab : a ≤ b) : Bound b f := by
  obtain ⟨C,hC⟩ := h
  exact ⟨C,fun n S => (hC n S).trans (Nat.mul_le_mul_left _ (Nat.pow_le_pow_right (by omega) hab))⟩
theorem plus (h : Bound a f) (j : Bound a g) : Bound a (fun n S => f n S+g n S) := by
  obtain ⟨C,hC⟩ := h; obtain ⟨D,hD⟩ := j
  exact ⟨C+D,fun n S => by simpa [Nat.add_mul] using Nat.add_le_add (hC n S) (hD n S)⟩
theorem times (h : Bound a f) (j : Bound b g) : Bound (a+b) (fun n S => f n S*g n S) := by
  obtain ⟨C,hC⟩ := h; obtain ⟨D,hD⟩ := j
  refine ⟨C*D,fun n S => (Nat.mul_le_mul (hC n S) (hD n S)).trans_eq ?_⟩
  rw [pow_add]; ring
theorem scale (c : ℕ) (h : Bound a f) : Bound a (fun n S => c*f n S) := by
  simpa using (constant c).times h
theorem addConst (h : Bound a f) (c : ℕ) : Bound a (fun n S => f n S+c) :=
  h.plus ((constant c).up (Nat.zero_le _))
end Bound

private theorem budget_order {k : ℕ}  :
    Bound 6 (fun _ (S : Encoded _ k) => S.graph.budget) ∧
    Bound 6 (fun _ (S : Encoded _ k) => outer S.graph) := by
  have t : Bound 2 (fun _ (S : Encoded _ k) => S.graph.total) := by
    refine ⟨Encoded.scale k,fun n S => (S.total_le).trans ?_⟩
    nlinarith [Nat.zero_le (Encoded.scale k*n)]
  exact ⟨(t.addConst 1).times ((t.times t).addConst 1),
    ((((t.scale 2).addConst 1).times (((t.times t).scale 2).addConst 1)).addConst 1)⟩

private theorem run_order {k : ℕ}  : Bound 8 (fun _ (S : Encoded _ k) => perRun S.graph) := by
  have h := (budget_order (k:=k)).1
  have N := Bound.size (k:=k)
  have hn : Bound (k:=k) 1 (fun n _ => n) := N.mono (fun _ _ => Nat.le_succ _)
  have n3 : Bound (k:=k) 3 (fun n _ => (n+1)^3) := ⟨1,fun _ _ => by simp⟩
  have hsum := (h.plus (hn.up (by decide : 1 ≤ 6))).addConst 1
  have visits : Bound 7 (fun _ (S : Encoded _ k) => S.graph.visitBudget) := hn.times hsum
  have aux : Bound 7 (fun _ (S : Encoded _ k) => overhead S.graph) :=
    ((n3.scale 50).up (by decide)).plus ((h.addConst 1).times ((hn.scale 4).addConst 1))
  exact ((N.scale 250).times visits).plus (N.times aux)

private def rawList {n k} (S : Encoded n k) := scan (script S.graph (input S.graph)) (fuel S.graph) 0

private theorem path_orders {k : ℕ}  :
    Bound 14 (fun _ (S : Encoded _ k) => (rawList S).steps) ∧
    Bound 6 (fun _ (S : Encoded _ k) => (rawList S).val.length) := by
  have outerBound := (budget_order (k:=k)).2
  have visits : Bound 6 (fun _ (S : Encoded _ k) =>
      Plan.boundaries id (S.graph.localLevels id) (fuel S.graph) 0) :=
    outerBound.mono (fun _ S => S.graph.local_boundaries_le _ _)
  exact ⟨((((run_order (k:=k)).scale 2).addConst 8).times visits).mono
    (fun _ S => scan_steps S.graph _ _),
    (visits.scale 2).mono (fun _ S => (scan_length S.graph _ _).le)⟩

private theorem ranking_order {k : ℕ}  :
    Bound 13 (fun _ (S : Encoded _ k) => (rankAll (input S.graph) (rawList S).val).steps) := by
  have len := (path_orders (k:=k)).2
  have hn : Bound (k:=k) 1 (fun n _ => n) := Bound.size.mono (fun _ _ => Nat.le_succ _)
  have n2 : Bound (k:=k) 2 (fun n _ => (n+1)^2) := ⟨1,fun _ _ => by simp⟩
  have square : Bound 12 (fun _ (S : Encoded _ k) => (rawList S).val.length^2) := by
    simpa only [pow_two] using len.times len
  exact (((((hn.scale 4).addConst 6).times square).plus
    (((((n2.scale 24).addConst 11).times len)).up (by decide))).addConst 2).mono
    (fun _ S => rank_steps _ _)

/-- A uniform bound in n for every chosen, possibly data-dependent k ≤ K. -/
theorem arithmetic_n14 (K : ℕ) :
    ∃ C : ℕ, ∀ n (S : Encoded n K), 0 < n → (onGraph S.graph).steps ≤ C*n^14 := by
  have prep : Bound (k:=K) 2 (fun _ S => (prepare S.graph).steps) :=
    ((show Bound (k:=K) 2 (fun n _ => (n+1)^2) from ⟨1, fun _ _ => by simp⟩).scale 5).mono
      (fun _ S => prepare_steps S.graph)
  have run := (path_orders (k:=K)).1
  have rank := (ranking_order (k:=K)).up (by decide : 13 ≤ 14)
  have h := (prep.up (by decide : 2 ≤ 14)).plus
    ((((Bound.constant (k:=K) 12).up (by decide : 0 ≤ 14)).plus run).plus rank)
  obtain ⟨D,hD⟩ := h
  refine ⟨D*2^14,fun n S hn => ?_⟩
  have bound : (onGraph S.graph).steps ≤ D*(n+1)^14 := hD n S
  have le : n+1 ≤ 2*n := by omega
  apply bound.trans
  simpa only [Nat.mul_pow,Nat.mul_assoc] using Nat.mul_le_mul_left D (Nat.pow_le_pow_left le 14)

/-- Every scored partition is reachable and every reachable partition is scored. -/
theorem scores_exact {n K : ℕ} (S : Encoded n K) (p : Part n) (q : ℚ) :
    (p,q) ∈ (onGraph S.graph).val.scores ↔
    (∃ r : ℝ, 0 ≤ r ∧ S.graph.Returns r id p) ∧ q = classical (input S.graph) p := by
  change (p,q) ∈ (rankAll (input S.graph) (rawList S).val).val.scores ↔ _
  rw [rank_scores, ← List.mem_toFinset, rawList, scan_spec]
  exact and_congr_left fun _ => S.graph.local_exact p

end Louvain.Metered.AutoProjection

#print axioms Louvain.Metered.AutoProjection.Encoded.scaling
#print axioms Louvain.Metered.AutoProjection.arithmetic_n14
#print axioms Louvain.Metered.AutoProjection.scores_exact

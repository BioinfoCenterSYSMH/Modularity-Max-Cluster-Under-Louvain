import Mathlib.Tactic.Ring

/-!
# The powers of n in the Seurat reference estimate

This module proves algebraic inequalities for the expression in section 4 of
MML 9080's POLYNOMIAL.md. It does not count instructions in an implementation.
The graph has n cells, m positive undirected edges, total integer weighted
degree T and total mass M. The factors S and I count starts and outer iterations.
The hypothesis T ≤ C m absorbs the fixed edge scaling into C. For a sparse
family, D bounds the ratio m/n. Neither constant depends on n in these uses.
-/

namespace SeuratBounds

/-- The number of integer coefficient pairs in the reference bounding box. -/
def boxSize (T M : ℕ) : ℕ := (T + 1) * (M ^ 2 + 1)

/-- The expression inside the arithmetic big-O bound in POLYNOMIAL.md. -/
def referenceExpr (S I n m T M : ℕ) : ℕ :=
  S * I * (n + m) * boxSize T M * (n ^ 3 + n * boxSize T M)

/-- If T ≤ a n^p and M ≤ b n^q, this coefficient multiplies n^(p + 2q). -/
def boxCoeff (a b : ℕ) : ℕ := (a + 1) * (b ^ 2 + 1)

/-- The three factors bound a scan, the coefficient box and the move term. -/
def coeff (e a b : ℕ) : ℕ :=
  (1 + e) * boxCoeff a b * (1 + boxCoeff a b)

theorem boxSize_le {n T M a b p q : ℕ} (hn : 1 ≤ n)
    (hT : T ≤ a * n ^ p) (hM : M ≤ b * n ^ q) :
    boxSize T M ≤ boxCoeff a b * n ^ (p + q * 2) := by
  have h₁ : T + 1 ≤ (a + 1) * n ^ p := by
    calc
      _ ≤ a * n ^ p + n ^ p := Nat.add_le_add hT (Nat.one_le_pow p n hn)
      _ = _ := by ring
  have h₂ : M ^ 2 + 1 ≤ (b ^ 2 + 1) * (n ^ q) ^ 2 := by
    calc
      _ ≤ (b * n ^ q) ^ 2 + (n ^ q) ^ 2 :=
        Nat.add_le_add (Nat.pow_le_pow_left hM 2)
          (Nat.one_le_pow 2 _ (Nat.one_le_pow q n hn))
      _ = _ := by ring
  unfold boxSize boxCoeff
  rw [pow_add n p, pow_mul n q]
  exact (Nat.mul_le_mul h₁ h₂).trans_eq (by ring)

/-- The scan has degree d. If the box has degree r = p + 2q ≥ 2,
the move term has degree at most 1 + r. -/
theorem referenceExpr_le {n m T M e a b d p q : ℕ} (S I : ℕ)
    (hn : 1 ≤ n) (hd : 1 ≤ d) (hr : 2 ≤ p + q * 2)
    (hm : m ≤ e * n ^ d) (hT : T ≤ a * n ^ p) (hM : M ≤ b * n ^ q) :
    referenceExpr S I n m T M ≤
      S * I * coeff e a b * n ^ (d + (p + q * 2) + (1 + (p + q * 2))) := by
  let r := p + q * 2
  have hscan : n + m ≤ (1 + e) * n ^ d := by
    calc
      _ ≤ n ^ d + e * n ^ d :=
        Nat.add_le_add (Nat.le_self_pow (Nat.ne_of_gt hd) n) hm
      _ = _ := by ring
  have hbox : boxSize T M ≤ boxCoeff a b * n ^ r := boxSize_le hn hT hM
  have hcube : n ^ 3 ≤ n ^ (1 + r) :=
    Nat.pow_le_pow_right hn (Nat.add_le_add_left hr 1)
  have hmoves : n ^ 3 + n * boxSize T M ≤ (1 + boxCoeff a b) * n ^ (1 + r) := by
    calc
      _ ≤ n ^ (1 + r) + n * (boxCoeff a b * n ^ r) :=
        Nat.add_le_add hcube (Nat.mul_le_mul_left n hbox)
      _ = _ := by rw [pow_add n 1 r]; ring
  unfold referenceExpr coeff
  rw [pow_add n (d + r), pow_add n d r]
  exact (Nat.mul_le_mul (Nat.mul_le_mul (Nat.mul_le_mul_left (S * I) hscan) hbox)
    hmoves).trans_eq (by ring)

/-- Objective 1 assigns each cell its weighted degree, so M = T. -/
theorem objectiveOne_dense {n m T C : ℕ} (S I : ℕ)
    (hn : 1 ≤ n) (hm : m ≤ n ^ 2) (hT : T ≤ C * m) :
    referenceExpr S I n m T T ≤ S * I * coeff 1 C C * n ^ 15 := by
  have ht := hT.trans (Nat.mul_le_mul_left C hm)
  exact referenceExpr_le (e := 1) (d := 2) (p := 2) (q := 2)
    S I hn (by decide) (by decide) (by simpa using hm) ht ht

/-- Objective 2 assigns unit mass to each cell, so M = n. -/
theorem objectiveTwo_dense {n m T C : ℕ} (S I : ℕ)
    (hn : 1 ≤ n) (hm : m ≤ n ^ 2) (hT : T ≤ C * m) :
    referenceExpr S I n m T n ≤ S * I * coeff 1 C 1 * n ^ 11 := by
  have ht := hT.trans (Nat.mul_le_mul_left C hm)
  exact referenceExpr_le (e := 1) (b := 1) (d := 2) (p := 2) (q := 1)
    S I hn (by decide) (by decide) (by simpa using hm) ht (by simp)

private theorem sparse_weight {n m T C D : ℕ} (hm : m ≤ D * n) (hT : T ≤ C * m) :
    T ≤ C * D * n ^ 1 := by
  simpa only [mul_assoc, pow_one] using hT.trans (Nat.mul_le_mul_left C hm)

/-- With a linear edge bound, the weighted-degree objective has exponent 8. -/
theorem objectiveOne_sparse {n m T C D : ℕ} (S I : ℕ)
    (hn : 1 ≤ n) (hm : m ≤ D * n) (hT : T ≤ C * m) :
    referenceExpr S I n m T T ≤ S * I * coeff D (C * D) (C * D) * n ^ 8 := by
  have ht := sparse_weight hm hT
  exact referenceExpr_le (e := D) (d := 1) (p := 1) (q := 1)
    S I hn (by decide) (by decide) (by simpa using hm) ht ht

/-- With a linear edge bound, the unit-mass objective has exponent 8. -/
theorem objectiveTwo_sparse {n m T C D : ℕ} (S I : ℕ)
    (hn : 1 ≤ n) (hm : m ≤ D * n) (hT : T ≤ C * m) :
    referenceExpr S I n m T n ≤ S * I * coeff D (C * D) 1 * n ^ 8 := by
  have ht := sparse_weight hm hT
  exact referenceExpr_le (e := D) (b := 1) (d := 1) (p := 1) (q := 1)
    S I hn (by decide) (by decide) (by simpa using hm) ht (by simp)

/-- Polynomial growth of starts and iterations adds their two degrees. -/
theorem polynomial_factors {n S I a b s i : ℕ} (K d : ℕ)
    (hS : S ≤ a * n ^ s) (hI : I ≤ b * n ^ i) :
    S * I * K * n ^ d ≤ a * b * K * n ^ (s + i + d) := by
  rw [pow_add n (s + i), pow_add n s]
  exact (Nat.mul_le_mul_right _ (Nat.mul_le_mul_right K (Nat.mul_le_mul hS hI))).trans_eq
    (by ring)

#print axioms objectiveOne_dense
#print axioms objectiveTwo_dense
#print axioms objectiveOne_sparse
#print axioms objectiveTwo_sparse
#print axioms polynomial_factors

end SeuratBounds

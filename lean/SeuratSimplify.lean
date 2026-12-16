import MassRoots
import SeuratAsymptotic

namespace Louvain.MassFlow

open SeuratBounds

variable {n : ℕ}

/-- A point and a right-limit evaluation at each boundary. The two terms
    inside the iteration charge strict improvements and local phases. -/
def scanBound (G : Weighted n) (S I : ℕ) : ℕ :=
  2 * (S * (2 + I * ((n + G.total) * (G.budget * (2*n+2)) +
    n * (2 * ((n + G.total) * (2*n*(n+1)+1)))))) * MassRoots.attemptBudget G

private theorem attempts_le_four (G : Weighted n) :
    MassRoots.attemptBudget G ≤ 4 * G.budget := by
  unfold MassRoots.attemptBudget Weighted.budget
  ring_nf
  omega

private theorem iteration_le (n T B : ℕ) (hn : 1 ≤ n) :
    (n + T) * (B * (2*n+2)) + n * (2 * ((n + T) * (2*n*(n+1)+1))) ≤
      10 * ((n + T) * (n^3 + n * B)) := by
  have h₁ : 2 * n + 2 ≤ 10 * n := by omega
  have h₂ : 2 * n * (n + 1) + 1 ≤ 5 * n^2 := by
    have hnn := Nat.le_self_pow (by decide : 2 ≠ 0) n
    rw [Nat.mul_add, Nat.mul_assoc, ← pow_two, Nat.mul_one]
    omega
  calc
    _ ≤ (n + T) * (B * (10*n)) + n * (2 * ((n + T) * (5*n^2))) :=
      Nat.add_le_add (Nat.mul_le_mul_left _ (Nat.mul_le_mul_left _ h₁))
        (Nat.mul_le_mul_left _ (Nat.mul_le_mul_left _ (Nat.mul_le_mul_left _ h₂)))
    _ = _ := by ring

/-- Here the scan-size parameter in the reference expression is the integer
    total weight, which bounds the number of positive directed edges. -/
theorem scanBound_le (G : Weighted n) (S I : ℕ) (hn : 1 ≤ n) (hI : 1 ≤ I) :
    scanBound G S I ≤ 96 * referenceExpr S I n G.total G.total G.volume := by
  let T := G.total
  let B := G.budget
  let L := (n + T) * (n^3 + n * B)
  have hL : 1 ≤ L := Nat.mul_pos (by omega : 0 < n + T)
    ((Nat.one_le_pow 3 n hn).trans (Nat.le_add_right _ _))
  have hIL : 1 ≤ I * L := Nat.mul_pos hI hL
  have hstep : 2 + I * ((n + T) * (B * (2*n+2)) +
      n * (2 * ((n + T) * (2*n*(n+1)+1)))) ≤ 12 * (I * L) := by
    calc
      _ ≤ 2 + I * (10 * L) :=
        Nat.add_le_add_left (Nat.mul_le_mul_left I (iteration_le n T B hn)) 2
      _ ≤ 2 * (I * L) + I * (10 * L) := Nat.add_le_add_right (by omega) _
      _ = _ := by ring
  unfold scanBound
  calc
    _ ≤ 2 * (S * (12 * (I * L))) * (4 * B) :=
      Nat.mul_le_mul (Nat.mul_le_mul_left 2 (Nat.mul_le_mul_left S hstep)) (attempts_le_four G)
    _ = _ := by
      have he : B = boxSize T G.volume := by simp [B, T, Weighted.budget, boxSize, sq]
      unfold L referenceExpr
      rw [he]
      unfold T
      ring

theorem degree_dense {C : ℕ} (g : Graph n) (S I : ℕ) (hn : 1 ≤ n) (hI : 1 ≤ I)
    (hT : g.total ≤ C * n^2) :
    scanBound (Weighted.degree g) S I ≤ 96 * (S * I * coeff C C C * n^15) := by
  apply (scanBound_le _ S I hn hI).trans
  rw [Weighted.degree_volume]
  exact Nat.mul_le_mul_left 96 (referenceExpr_le (d := 2) (p := 2) (q := 2)
    S I hn (by decide) (by decide) hT hT hT)

theorem unit_dense {C : ℕ} (g : Graph n) (U S I : ℕ) (hn : 1 ≤ n) (hI : 1 ≤ I)
    (hT : g.total ≤ C * n^2) :
    scanBound (Weighted.unitMass g U) S I ≤ 96 * (S * I * coeff C C 1 * n^11) := by
  apply (scanBound_le _ S I hn hI).trans
  rw [Weighted.unit_volume]
  exact Nat.mul_le_mul_left 96 (referenceExpr_le (b := 1) (d := 2) (p := 2) (q := 1)
    S I hn (by decide) (by decide) hT hT (by simp))

theorem degree_sparse {D : ℕ} (g : Graph n) (S I : ℕ) (hn : 1 ≤ n) (hI : 1 ≤ I)
    (hT : g.total ≤ D * n) :
    scanBound (Weighted.degree g) S I ≤ 96 * (S * I * coeff D D D * n^8) := by
  apply (scanBound_le _ S I hn hI).trans
  rw [Weighted.degree_volume]
  have ht : g.total ≤ D * n^1 := by simpa only [pow_one] using hT
  exact Nat.mul_le_mul_left 96 (referenceExpr_le (d := 1) (p := 1) (q := 1)
    S I hn (by decide) (by decide) ht ht ht)

theorem unit_sparse {D : ℕ} (g : Graph n) (U S I : ℕ) (hn : 1 ≤ n) (hI : 1 ≤ I)
    (hT : g.total ≤ D * n) :
    scanBound (Weighted.unitMass g U) S I ≤ 96 * (S * I * coeff D D 1 * n^8) := by
  apply (scanBound_le _ S I hn hI).trans
  rw [Weighted.unit_volume]
  have ht : g.total ≤ D * n^1 := by simpa only [pow_one] using hT
  exact Nat.mul_le_mul_left 96 (referenceExpr_le (b := 1) (d := 1) (p := 1) (q := 1)
    S I hn (by decide) (by decide) ht ht (by simp))

private theorem snn_total {k : ℕ} (g : SNN n k) (hk : 0 < k) :
    g.graph.total ≤ SNN.scale k * n^2 :=
  (g.total_le hk).trans_eq (by ring)

theorem snn_degree_dense {k : ℕ} (g : SNN n k) (S I : ℕ) (hk : 0 < k)
    (hn : 1 ≤ n) (hI : 1 ≤ I) :
    scanBound (Weighted.degree g.graph) S I ≤
      96 * (S * I * coeff (SNN.scale k) (SNN.scale k) (SNN.scale k) * n^15) :=
  degree_dense _ S I hn hI (snn_total g hk)

theorem snn_unit_dense {k : ℕ} (g : SNN n k) (U S I : ℕ) (hk : 0 < k)
    (hn : 1 ≤ n) (hI : 1 ≤ I) :
    scanBound (Weighted.unitMass g.graph U) S I ≤
      96 * (S * I * coeff (SNN.scale k) (SNN.scale k) 1 * n^11) :=
  unit_dense _ U S I hn hI (snn_total g hk)

end Louvain.MassFlow

import MassGraph
import SeuratJaccard

namespace Louvain

open Finset

/-- Classical modularity always uses the weighted-degree objective at one,
including when a different objective generated the partition. -/
def classicalQ {n : ℕ} (g : Graph n) (p : Part n) : Option ℚ :=
  if g.total = 0 then none else some ((g.form (g.code p)).q 1 / (g.total : ℚ)^2)

namespace SNN

variable {n k : ℕ} (S : SNN n k)

/-- The original rational graph, before clearing denominators. -/
def rawClassicalQ (p : Part n) : Option ℚ :=
  if S.rawTotal = 0 then none else some ((S.seuratRawForm p).q 1 / S.rawTotal^2)

theorem raw_total_zero_iff (hk : 0 < k) : S.graph.total = 0 ↔ S.rawTotal = 0 := by
  have hscale := (scale_posQ k).ne'
  calc
    _ ↔ (S.graph.total : ℚ) = 0 := by simp
    _ ↔ _ := by rw [S.scale_total hk, mul_eq_zero, or_iff_right hscale]

/-- Objective 1 has a common positive scale factor at every resolution. -/
theorem degree_score_raw (hk : 0 < k) (p : Part n) (r : ℝ) :
    (Weighted.degree S.graph).score r p =
      (scale k : ℝ)^2 * (S.seuratRawForm p).v r :=
  S.seurat_full_score_scaling hk p r

theorem degree_value_raw (hk : 0 < k) (p : Part n) (r : ℚ) :
    (S.graph.form (S.graph.code p)).q r =
      (scale k : ℚ)^2 * (S.seuratRawForm p).q r := by
  apply Rat.cast_injective (α := ℝ)
  rw [Form.cast_q, Rat.cast_mul, Rat.cast_pow, Rat.cast_natCast, Form.cast_q]
  exact S.seurat_full_score_scaling hk p r

/-- The scale cancels from the normalized score. Both sides are undefined
on a graph with zero total weight. -/
theorem classicalQ_raw (hk : 0 < k) (p : Part n) :
    classicalQ S.graph p = S.rawClassicalQ p := by
  unfold classicalQ rawClassicalQ
  simp only [S.raw_total_zero_iff hk]
  split
  · rfl
  · rw [S.degree_value_raw hk, S.scale_total hk, mul_pow,
        mul_div_mul_left _ _ (pow_ne_zero 2 (scale_posQ k).ne')]

/-- Sum over ordered within-group pairs of unit masses. -/
def seuratRawUnitForm (p : Part n) : Form :=
  ⟨∑ a, ∑ b, if p a = p b then S.rawWeight a b else 0,
   ∑ a, ∑ b, if p a = p b then (1 : ℚ) else 0⟩

/-- Objective 2 divides each integer edge by the common scale. It needs
no division by the total edge weight, including on an edgeless graph. -/
theorem unitMass_form_raw (hk : 0 < k) (p : Part n) :
    let g := Weighted.unitMass S.graph (scale k)
    g.form (g.code p) = S.seuratRawUnitForm p := by
  have edges : (Graph.inside p S.graph.weight : ℚ) =
      (scale k : ℚ) * ∑ a, ∑ b, if p a = p b then S.rawWeight a b else 0 := by
    simp only [Graph.inside, Nat.cast_sum, mul_sum, Nat.cast_ite, Nat.cast_zero,
      S.scale_weight hk, mul_ite, mul_zero]
  apply Form.ext
  · simp only [Weighted.form, Weighted.code, Weighted.weight, Weighted.unitMass,
      seuratRawUnitForm, edges]
    rw [one_div, inv_mul_cancel_left₀ (scale_posQ k).ne']
  · simp only [Weighted.form, Weighted.code, Weighted.unitMass, seuratRawUnitForm,
      Graph.inside, Nat.cast_sum, Nat.cast_ite, Nat.cast_zero, one_mul, Nat.cast_one]

theorem unitMass_score_raw (hk : 0 < k) (p : Part n) (r : ℝ) :
    (Weighted.unitMass S.graph (scale k)).score r p =
      (S.seuratRawUnitForm p).v r := by
  rw [Weighted.score, S.unitMass_form_raw hk p]

/-- The ordered-pair sum is the sum of squared community masses. -/
theorem mass_square_sum (p : Part n) (d : Fin n → ℚ) :
    (∑ a, ∑ b, if p a = p b then d a * d b else 0) =
      ∑ g, (∑ a, if p a = g then d a else 0)^2 := by
  simp only [pow_two, Finset.sum_mul]
  simp only [Finset.mul_sum]
  rw [Finset.sum_comm (s := (univ : Finset (Fin n))) (t := (univ : Finset (Fin n)))
      (f := fun g a => ∑ b, (if p a = g then d a else 0) * (if p b = g then d b else 0))]
  apply sum_congr rfl
  intro a _
  rw [Finset.sum_comm (s := (univ : Finset (Fin n))) (t := (univ : Finset (Fin n)))
      (f := fun g b => (if p a = g then d a else 0) * (if p b = g then d b else 0))]
  apply sum_congr rfl
  intro b _
  simp [ite_mul, eq_comm (a := p b) (b := p a)]

theorem unitMass_explicit (hk : 0 < k) (p : Part n) (r : ℝ) :
    (Weighted.unitMass S.graph (scale k)).score r p =
      ((∑ a, ∑ b, if p a = p b then S.rawWeight a b else 0 : ℚ) : ℝ) -
      r * ((∑ g, (∑ a, if p a = g then (1 : ℚ) else 0)^2 : ℚ) : ℝ) := by
  have he := mass_square_sum p (fun _ => 1)
  simp only [one_mul] at he
  rw [S.unitMass_score_raw hk, Form.v, seuratRawUnitForm]
  simp only [he]

theorem degree_explicit (hk : 0 < k) (p : Part n) (r : ℝ) :
    (Weighted.degree S.graph).score r p = (scale k : ℝ)^2 *
      (((S.rawTotal * ∑ a, ∑ b, if p a = p b then S.rawWeight a b else 0 : ℚ) : ℝ) -
      r * ((∑ g, (∑ a, if p a = g then S.rawDeg a else 0)^2 : ℚ) : ℝ)) := by
  rw [S.degree_score_raw hk, Form.v, seuratRawForm]
  simp only [mass_square_sum]

/-- Standard weighted modularity: internal weight fraction minus the sum of
squared degree fractions, with directed edge totals in both denominators. -/
theorem classicalQ_explicit (hk : 0 < k) (p : Part n) :
    classicalQ S.graph p =
      if S.rawTotal = 0 then none else some
        ((∑ a, ∑ b, if p a = p b then S.rawWeight a b else 0) / S.rawTotal -
         ∑ g, ((∑ a, if p a = g then S.rawDeg a else 0) / S.rawTotal)^2) := by
  rw [S.classicalQ_raw hk, rawClassicalQ]
  split
  · rfl
  · rename_i h
    apply congrArg some
    have ratios (f : Fin n → ℚ) :
        (∑ g, (f g / S.rawTotal)^2) = (∑ g, (f g)^2) / S.rawTotal^2 := by
      simp only [div_pow]
      simp only [div_eq_mul_inv, Finset.sum_mul]
    simp only [seuratRawForm, Form.q, one_mul, mass_square_sum]
    rw [ratios (fun g => ∑ a, if p a = g then S.rawDeg a else 0)]
    field_simp
    ring

end SNN
end Louvain

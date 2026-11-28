import LeidenScore
import LocalGain

namespace Louvain.Leiden
open Finset
open scoped BigOperators

variable {n : ℕ} (A : Support n)

def blockDegree (u : Part n) (i : Fin n) : ℕ :=
  ∑ a, if u a = i then outdeg A a else 0

def groupDegree (p : Part n) (c : Fin n) : ℕ :=
  ∑ a, if p a = c then outdeg A a else 0

def residualDegree (u p : Part n) (i c : Fin n) : ℕ :=
  ∑ a, if u a ≠ i ∧ p a = c then outdeg A a else 0

private theorem in_eq_out (hs : ∀ a b, A a b = A b a) (a : Fin n) :
    indeg A a = outdeg A a := by
  unfold indeg outdeg
  apply sum_congr rfl
  intro b _
  simp only [w, hs b a]

private theorem cross_null (u p : Part n) (i c : Fin n) :
    Graph.cross u p i c (fun a b => outdeg A a * outdeg A b) =
      blockDegree A u i * residualDegree A u p i c := by
  unfold Graph.cross blockDegree residualDegree
  rw [sum_mul]
  apply sum_congr rfl
  intro a _
  rw [mul_sum]
  apply sum_congr rfl
  intro b _
  by_cases ha : u a = i <;> by_cases hb : u b = i <;> by_cases hc : p b = c <;>
    simp [Graph.term, ha, hb, hc]

private theorem residual_add (u p : Part n) (i old c : Fin n)
    (belongs : ∀ a, u a = i → p a = old) :
    residualDegree A u p i c + (if old = c then blockDegree A u i else 0) =
      groupDegree A p c := by
  unfold residualDegree blockDegree groupDegree
  by_cases h : old = c
  · subst c
    simp only [if_true, ← sum_add_distrib]
    apply sum_congr rfl
    intro a _
    by_cases ha : u a = i
    · simp [ha, belongs a ha]
    · simp [ha]
  · simp only [if_neg h, add_zero]
    apply sum_congr rfl
    intro a _
    by_cases ha : u a = i
    · simp [ha, belongs a ha, h]
    · simp [ha]

/-- The scaled full RB-quality difference equals the implementation's affine
gain, for a vertex or an entire contracted block. Self loops and internal
edges of the moving block cancel. Old labels need not be consecutive. -/
theorem rb_move_gain (hs : ∀ a b, A a b = A b a) (u p : Part n)
    (i old target : Fin n) (distinct : old ≠ target)
    (belongs : ∀ a, u a = i → p a = old) (r : ℝ) :
    score A (Graph.assign u p i target) r - score A p r =
      2 * (mass A : ℝ) *
        ((Graph.cross u p i target (w A) : ℝ) - Graph.cross u p i old (w A)) +
      r * 2 * (blockDegree A u i : ℝ) *
        ((groupDegree A p old : ℝ) - blockDegree A u i - groupDegree A p target) := by
  have orig : Graph.assign u p i old = p := by
    funext a
    by_cases ha : u a = i
    · simp [Graph.assign, ha, belongs a ha]
    · simp [Graph.assign, ha]
  have weightSym (a b : Fin n) : w A a b = w A b a := by simp only [w, hs a b]
  have decomp (c : Fin n) :
      score A (Graph.assign u p i c) r =
      (mass A : ℝ) * ((Graph.base u p i (w A) : ℝ) + 2 * Graph.cross u p i c (w A)) -
      r * ((Graph.base u p i (fun a b => outdeg A a * outdeg A b) : ℝ) +
            2 * blockDegree A u i * residualDegree A u p i c) := by
    unfold score observed penalty
    simp only [in_eq_out A hs]
    rw [Graph.split_inside u p i c (w A) weightSym,
        Graph.split_inside u p i c (fun a b => outdeg A a * outdeg A b) (fun a b => Nat.mul_comm _ _),
        cross_null]
    push_cast
    ring
  have oldvol := residual_add A u p i old old belongs
  have newvol := residual_add A u p i old target belongs
  simp only [if_true] at oldvol
  simp only [if_neg distinct, add_zero] at newvol
  have oldreal : (residualDegree A u p i old : ℝ) + blockDegree A u i = groupDegree A p old := by
    exact_mod_cast oldvol
  have decompOld := decomp old
  rw [orig] at decompOld
  rw [decomp target, decompOld, newvol, ← oldreal]
  ring

/-- MML compares against the same 10 binary64 epsilons as the positive-move
baseline in unnormalised RB units. Multiplication avoids rational division. -/
theorem rb_threshold_iff (p q : Part n) (r : ℝ) :
    score A q r > score A p r + (mass A : ℝ) * (tolerance : ℝ) ↔
      (2 : ℝ)^52 * (score A q r - score A p r) - 10 * mass A > 0 := by
  norm_num [tolerance]
  constructor <;> intro h <;> linarith

end Louvain.Leiden

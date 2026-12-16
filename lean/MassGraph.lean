import SeuratLabels
import SeuratOrder
import SeuratFuel

namespace Louvain
open Finset
open scoped BigOperators

/-- With coefficient c, the score is c X - r Y. It is T X - r Y
for weighted degrees and X/U - r Y for unit masses. -/
structure Weighted (n : ℕ) where
  original : Graph n
  mass : Fin n → ℕ
  factor : ℚ

namespace Weighted
variable {n : ℕ} (G : Weighted n)
abbrev weight := G.original.weight
abbrev total := G.original.total
def volume := ∑ i, G.mass i
def degree (g : Graph n) : Weighted n := ⟨g,g.deg,g.total⟩
def unitMass (g : Graph n) (U : ℕ) : Weighted n := ⟨g,fun _ => 1,1/(U : ℚ)⟩
@[simp] theorem degree_volume (g : Graph n) : (degree g).volume = g.total := rfl
@[simp] theorem unit_volume (g : Graph n) (U : ℕ) : (unitMass g U).volume = n := by
  simp [volume, unitMass]
open Graph (inside inside_le term base assign cross split_inside shift)
abbrev Code := Fin (G.total + 1) × Fin (G.volume * G.volume + 1)
def budget := (G.total + 1) * (G.volume * G.volume + 1)
theorem budget_eq : G.budget = Fintype.card G.Code := by simp [budget,Code]
def code (p : Part n) : G.Code :=
  (⟨inside p G.weight, Nat.lt_succ_of_le (inside_le p _)⟩,
   ⟨inside p (fun i j => G.mass i * G.mass j), Nat.lt_succ_of_le (by
     apply (inside_le p _).trans_eq
     simp only [← Finset.mul_sum, ← Finset.sum_mul, volume])⟩)
def form (i : G.Code) : Form := ⟨G.factor * i.1.val, i.2.val⟩
noncomputable def score (r : ℝ) (p : Part n) := (G.form (G.code p)).v r

noncomputable def atReal (G : Weighted n) (r : ℝ) : Menu G.Code → ℕ := fun m => point G.form m r
noncomputable def rank (r : ℝ) (p : Part n) :=
  (univ.filter (fun c : G.Code => G.score r p < (G.form c).v r)).card
theorem rank_drops {p q : Part n} {r : ℝ} (h : G.score r p < G.score r q) :
    G.rank r q < G.rank r p := by
  apply card_lt_card
  apply ssubset_iff_subset_ne.mpr
  constructor
  · intro c hc
    exact mem_filter.mpr ⟨mem_univ _,h.trans (mem_filter.mp hc).2⟩
  · intro he
    have hc : G.code q ∈ univ.filter (fun c : G.Code => G.score r p < (G.form c).v r) :=
      mem_filter.mpr ⟨mem_univ _, h⟩
    rw [← he] at hc
    exact (lt_irrefl _) (mem_filter.mp hc).2

def volU (u : Part n) (i : Fin n) := ∑ a, if u a = i then G.mass a else 0
def volT (u p : Part n) (i t : Fin n) :=
  ∑ b, if u b ≠ i ∧ p b = t then G.mass b else 0

theorem cross_deg (u p : Part n) (i t : Fin n) :
    cross u p i t (fun a b => G.mass a * G.mass b) = G.volU u i * G.volT u p i t := by
  unfold volU volT cross
  rw [Finset.sum_mul]
  apply sum_congr rfl; intro a _
  rw [Finset.mul_sum]
  apply sum_congr rfl; intro b _
  by_cases h1 : u a = i <;> by_cases h2 : u b = i <;> by_cases h3 : p b = t <;>
    simp [term,h1,h2,h3]

def offset (u p : Part n) (i : Fin n) : Form :=
  ⟨G.factor * base u p i G.weight, base u p i (fun a b => G.mass a * G.mass b)⟩
def localLine (u p : Part n) (i t : Fin n) : Form :=
  ⟨G.factor * cross u p i t G.weight, (G.volU u i : ℚ) * G.volT u p i t⟩
theorem full_eq_local (u p : Part n) (i t : Fin n) :
    G.form (G.code (assign u p i t)) = shift (G.offset u p i) (G.localLine u p i t) := by
  have h1 := split_inside u p i t G.weight G.original.symm
  have h2 := split_inside u p i t (fun a b => G.mass a * G.mass b) (fun a b => Nat.mul_comm _ _)
  rw [G.cross_deg] at h2
  apply Form.ext
  · change G.factor * (inside (assign u p i t) G.weight : ℕ) = _
    rw [h1]; simp [Graph.shift,offset,localLine]; ring
  · change (inside (assign u p i t) (fun a b => G.mass a * G.mass b) : ℕ) = (_ : ℚ)
    rw [h2]; simp [Graph.shift,offset,localLine]


end Weighted
end Louvain

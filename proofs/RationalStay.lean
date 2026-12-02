import Std.Tactic

/-!
Integer pointwise certificates used by the Simple Louvain stay shortcuts.
At one rational endpoint a common positive scaling turns every contribution
into an integer. Each other vertex is assigned to exactly one of the source
group, one fixed challenger, or their complement. These lemmas concern the
decision bounds; they are independent of the native implementation.
-/
namespace MML.RationalStay

inductive Side where
  | source | challenger | outside

abbrev Contributions := List (Side × Int)

def source : Contributions → Int
  | [] => 0
  | (.source, x) :: xs => x + source xs
  | _ :: xs => source xs

def challenger : Contributions → Int
  | [] => 0
  | (.challenger, x) :: xs => x + challenger xs
  | _ :: xs => challenger xs

def budget : Contributions → Int
  | [] => 0
  | (_, x) :: xs => max x 0 + budget xs

theorem disjointScores (xs : Contributions) :
    source xs + challenger xs ≤ budget xs := by
  induction xs with
  | nil => decide
  | cons v xs ih =>
    obtain ⟨side, x⟩ := v
    have hx : x ≤ max x 0 := Int.le_max_left _ _
    have hz : 0 ≤ max x 0 := Int.le_max_right _ _
    cases side <;> simp only [source, challenger, budget] <;> omega

theorem certifiedStay (xs : Contributions) (lo hi : Int)
    (hlo : lo ≤ source xs) (hhi : budget xs ≤ hi)
    (cert : hi ≤ 2 * lo) : challenger xs ≤ source xs := by
  have h := disjointScores xs
  omega

theorem singletonStay (xs : Contributions) (original : source xs = 0)
    (zeroBudget : budget xs = 0) : challenger xs ≤ source xs := by
  have h := disjointScores xs
  omega

-- For affine scores the interior score difference, up to positive scaling,
-- is a nonnegative linear combination of the endpoint differences.
theorem interiorStay (s₀ c₀ s₁ c₁ a b : Int)
    (ha : 0 ≤ a) (hb : 0 ≤ b) (h₀ : c₀ ≤ s₀) (h₁ : c₁ ≤ s₁) :
    a * c₀ + b * c₁ ≤ a * s₀ + b * s₁ :=
  Int.add_le_add (Int.mul_le_mul_of_nonneg_left h₀ ha)
    (Int.mul_le_mul_of_nonneg_left h₁ hb)

end MML.RationalStay

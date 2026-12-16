import Mathlib.Data.List.Rotate
import Mathlib.Algebra.BigOperators.Group.List.Basic

/-!
# Work charged to a cyclic visit order

For any initial cursor, the first k visits with k at most the list length
read exactly a prefix of the rotated order. Their total nonnegative weight
is bounded by the weight of one complete traversal, including wraparound.
-/

namespace Louvain.Cycle

variable {α : Type} (w : α → ℕ) (xs : List α)

def one (cursor : ℕ) : ℕ :=
  match xs[cursor % xs.length]? with
  | none => 0
  | some a => w a

def allowance : ℕ → ℕ → ℕ
  | _, 0 => 0
  | c, k + 1 => one w xs c + allowance (c + 1) k

theorem allowance_eq_take (cursor k : ℕ) (h : k ≤ xs.length) :
    allowance w xs cursor k = (((xs.rotate cursor).take k).map w).sum := by
  induction k generalizing cursor with
  | zero => simp [allowance]
  | succ k ih =>
    have hpos : 0 < xs.length := by omega
    have hindex : (xs.rotate cursor)[0]? = xs[cursor % xs.length]? := by
      rw [List.getElem?_rotate hpos, Nat.zero_add]
    have hlength := List.length_rotate xs cursor
    cases hrot : xs.rotate cursor with
    | nil =>
      rw [hrot, List.length_nil] at hlength
      omega
    | cons a ys =>
      rw [hrot, List.length_cons] at hlength
      have hk : k ≤ ys.length := by omega
      have hw : one w xs cursor = w a := by rw [one, ← hindex, hrot]; rfl
      rw [allowance, hw, ih (cursor + 1) (by omega), ← List.rotate_rotate, hrot,
        List.rotate_cons_succ ys a 0, List.rotate_zero, List.take_append_of_le_length hk]
      simp

theorem allowance_le (cursor k : ℕ) (h : k ≤ xs.length) :
    allowance w xs cursor k ≤ (xs.map w).sum := by
  rw [allowance_eq_take w xs cursor k h]
  let ys := xs.rotate cursor
  calc
    _ ≤ ((ys.take k).map w).sum + ((ys.drop k).map w).sum := Nat.le_add_right _ _
    _ = (ys.map w).sum := by rw [← List.sum_append, ← List.map_append, List.take_append_drop]
    _ = (xs.map w).sum := ((List.rotate_perm xs cursor).map w).sum_eq

theorem allowance_full (cursor : ℕ) :
    allowance w xs cursor xs.length = (xs.map w).sum := by
  rw [allowance_eq_take w xs cursor xs.length le_rfl]
  have htake : (xs.rotate cursor).take xs.length = xs.rotate cursor := by
    simpa only [List.length_rotate] using List.take_length (l := xs.rotate cursor)
  rw [htake]
  exact ((List.rotate_perm xs cursor).map w).sum_eq

#print axioms allowance_le
#print axioms allowance_full

end Louvain.Cycle

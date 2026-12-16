import MassFlow

namespace Louvain.MassFlow

open Finset
open SeuratExact (representatives representative_labels)

variable {n : ℕ}

/-- One empty option plus the total integer degree of the moving unit.
    The degree charges the original edges, even for a contracted unit. -/
def rowCost (G : Weighted n) (u : Part n) (a : Fin n) : ℕ :=
  1 + ∑ x, if u x = u a then G.original.deg x else 0

/-- A whole sweep visits each unit once, so each original degree is charged once. -/
theorem row_total (G : Weighted n) (u : Part n) (order : List (Fin n))
    (h : order.Perm (representatives u)) :
    (order.map (rowCost G u)).sum ≤ n + G.total := by
  let cost := fun c : Fin n => 1 + ∑ x, if u x = c then G.original.deg x else 0
  have nodup : ((representatives u).map u).Nodup := by
    rw [representative_labels]
    exact (List.nodup_finRange n).filter _
  rw [(h.map (rowCost G u)).sum_eq]
  change ((representatives u).map (cost ∘ u)).sum ≤ _
  rw [← List.map_map, ← List.sum_toFinset cost nodup]
  calc
    _ ≤ ∑ c, cost c := Finset.sum_le_sum_of_subset (Finset.subset_univ _)
    _ = n + G.total := by
      unfold cost
      rw [Finset.sum_add_distrib, Finset.sum_comm]
      simp [Weighted.total, Graph.total]

/-- At most one unit of charge is needed per nonempty target. A directed
    edge contributes to at most one target, determined by its endpoint. -/
theorem row_bound (G : Weighted n) (u p : Part n) (a e : Fin n) :
    (menu G u p a e).options.card ≤ rowCost G u a := by
  let linked := fun t => Graph.cross u p (u a) t G.weight
  have labelCost : (targets G u p a).card ≤ ∑ t, linked t := by
    calc
      _ = ∑ _ ∈ targets G u p a, 1 := Finset.card_eq_sum_ones _
      _ ≤ ∑ t ∈ targets G u p a, linked t := by
        apply Finset.sum_le_sum
        intro t ht
        exact (Finset.mem_filter.mp ht).2
      _ ≤ _ := Finset.sum_le_sum_of_subset (Finset.subset_univ _)
  have edgeCost : (∑ t, linked t) ≤ ∑ x, if u x = u a then G.original.deg x else 0 := by
    unfold linked Graph.cross
    rw [Finset.sum_comm]
    apply Finset.sum_le_sum
    intro x _
    rw [Finset.sum_comm]
    by_cases hx : u x = u a
    · rw [if_pos hx]
      unfold Graph.deg
      apply Finset.sum_le_sum
      intro y _
      by_cases hy : u y = u a
      · simp [Graph.term, hy]
      · simp [Graph.term, hx, hy, Weighted.weight]
    · simp [Graph.term, hx]
  unfold menu rowCost
  apply (Finset.card_insert_le _ _).trans
  rw [Nat.add_comm 1]
  exact Nat.add_le_add_right (Finset.card_image_le.trans (labelCost.trans edgeCost)) 1

end Louvain.MassFlow

import SeuratLabels

namespace Louvain.SeuratTie

open Finset SeuratExact

variable {n : ℕ}

/-- Each moving unit contributes its current label once, however many original
    cells it contains. -/
def H (u p : Part n) : ℕ :=
  ∑ x ∈ (representatives u).toFinset, (p x).val

def D (u p : Part n) : ℕ :=
  (n - Graph.count p) * (n + 1) + H u p

private theorem representatives_injective (u : Part n) :
    Set.InjOn u ↑(representatives u).toFinset := by
  apply Finset.card_image_iff.mp
  apply Nat.le_antisymm Finset.card_image_le
  have covered : units u ⊆ (representatives u).toFinset.image u := by
    intro i hi
    obtain ⟨v, _, hv⟩ := Finset.mem_image.mp hi
    obtain ⟨x, hx, h⟩ := exists_representative u v
    exact Finset.mem_image.mpr ⟨x, List.mem_toFinset.mpr hx, h.trans hv⟩
  calc
    _ ≤ (representatives u).length := List.toFinset_card_le _
    _ = Graph.count u := representatives_length_eq u
    _ ≤ _ := Finset.card_le_card covered

/-- Moving one unit replaces exactly one summand, even at a contracted level. -/
private theorem h_assign (u p : Part n) (a t : Fin n) (hp : Graph.respects u p) :
    H u (Graph.assign u p (u a) t) + (p a).val = H u p + t.val := by
  obtain ⟨x, hx, ha⟩ := exists_representative u a
  let reps := (representatives u).toFinset
  have member : x ∈ reps := List.mem_toFinset.mpr hx
  let q := Graph.assign u p (u a) t
  have same : (∑ v ∈ reps.erase x, (q v).val) = ∑ v ∈ reps.erase x, (p v).val := by
    refine Finset.sum_congr rfl ?_
    intro v hv
    obtain ⟨ne, mem⟩ := Finset.mem_erase.mp hv
    have outside : u v ≠ u a := fun h =>
      ne (representatives_injective u mem member (h.trans ha.symm))
    simp only [q, Graph.assign, if_neg outside]
  have hxq : q x = t := if_pos ha
  have hxp : p x = p a := hp x a ha
  change (∑ v ∈ reps, (q v).val) + (p a).val = (∑ v ∈ reps, (p v).val) + t.val
  rw [← Finset.sum_erase_add reps (fun v => (q v).val) member,
      ← Finset.sum_erase_add reps (fun v => (p v).val) member, same, hxq, hxp]
  exact Nat.add_right_comm _ _ _

theorem d_bound (u p : Part n) : D u p ≤ 2 * n * (n + 1) := by
  have size : (representatives u).toFinset.card ≤ n :=
    (List.toFinset_card_le _).trans (representatives_length_le u)
  have h : H u p ≤ n * (n + 1) := by
    unfold H
    calc
      _ ≤ ∑ _ ∈ (representatives u).toFinset, (n + 1) :=
        Finset.sum_le_sum (fun i _ => (p i).isLt.le.trans (Nat.le_succ n))
      _ = (representatives u).toFinset.card * (n + 1) := by simp
      _ ≤ _ := Nat.mul_le_mul_right _ size
  rw [D, two_mul, Nat.add_mul]
  exact Nat.add_le_add (Nat.mul_le_mul_right _ (Nat.sub_le _ _)) h

theorem d_move (u p : Part n) (a t : Fin n) (hp : Graph.respects u p) :
    D u (Graph.assign u p (u a) t) ≤ D u p + (2 * n + 1) := by
  let q := Graph.assign u p (u a) t
  have covered : units p ⊆ insert (p a) (units q) := by
    intro c hc
    obtain ⟨x, _, hx⟩ := Finset.mem_image.mp hc
    by_cases he : u x = u a
    · exact Finset.mem_insert.mpr (.inl (hx.symm.trans (hp x a he)))
    · exact Finset.mem_insert.mpr (.inr (Finset.mem_image.mpr
        ⟨x, Finset.mem_univ x, by simpa only [q, Graph.assign, if_neg he] using hx⟩))
  have hc : Graph.count p ≤ Graph.count q + 1 :=
    (Finset.card_le_card covered).trans (Finset.card_insert_le _ _)
  have h := Nat.mul_le_mul_right (n + 1)
    (show n - Graph.count q ≤ n - Graph.count p + 1 by omega)
  rw [Nat.succ_mul] at h
  have hh := h_assign u p a t hp
  change D u q ≤ _
  change H u q + _ = _ at hh
  unfold D
  omega

theorem d_split (u p : Part n) (a t : Fin n) (hp : Graph.respects u p)
    (hc : Graph.count p < Graph.count (Graph.assign u p (u a) t)) :
    D u (Graph.assign u p (u a) t) < D u p := by
  have hq : Graph.count (Graph.assign u p (u a) t) ≤ n := by
    rw [← representatives_length_eq]
    exact representatives_length_le _
  have h := Nat.mul_le_mul_right (n + 1)
    (show n - Graph.count (Graph.assign u p (u a) t) + 1 ≤ n - Graph.count p by omega)
  rw [Nat.succ_mul] at h
  have hh := h_assign u p a t hp
  unfold D
  omega

theorem d_switch (u p : Part n) (a t : Fin n) (hp : Graph.respects u p)
    (hc : Graph.count p = Graph.count (Graph.assign u p (u a) t)) (ht : t < p a) :
    D u (Graph.assign u p (u a) t) < D u p := by
  have hh := h_assign u p a t hp
  unfold D
  rw [hc]
  omega

end Louvain.SeuratTie

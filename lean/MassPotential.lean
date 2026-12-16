import MassFlow
import SeuratTie

namespace Louvain.MassFlow
open Finset SeuratTie
variable {n : ℕ}

/-- A single strict score improvement can pay for a loss of at most
2n+1 in the secondary potential. This avoids paying its entire n² range
every time the objective improves. -/
noncomputable def potential (G : Weighted n) (u : Part n) (r : ℝ) (p : Part n) :=
  G.rank r p * (2*n+2) + D u p

theorem potential_tie (G : Weighted n) (u : Part n) (r : ℝ) {p q : Part n}
    (h : G.score r q = G.score r p) (hd : D u q < D u p) :
    potential G u r q < potential G u r p := by
  have eq : G.rank r q = G.rank r p := by simp [Weighted.rank,h]
  unfold potential
  rw [eq]
  exact Nat.add_lt_add_left hd _

theorem potential_gain (G : Weighted n) (u : Part n) (r : ℝ) (p : Part n) (a t : Fin n)
    (hp : Graph.respects u p) (h : G.score r p < G.score r (Graph.assign u p (u a) t)) :
    potential G u r (Graph.assign u p (u a) t) < potential G u r p := by
  have hd := d_move u p a t hp
  have hl := Nat.mul_le_mul_right (2*n+2) (Nat.succ_le_of_lt (G.rank_drops h))
  rw [Nat.succ_mul] at hl
  unfold potential
  omega

theorem visit_spends (G : Weighted n) (u p : Part n) (a e : Fin n) (r : ℝ)
    (hr : 0 ≤ r) (hp : Graph.respects u p) (he : e ∉ remaining u p a)
    (hlifo : p a ∉ remaining u p a → e = p a) :
    let q := (visit G u p a e).run (G.atReal r)
    q = p ∨ potential G u r q < potential G u r p := by
  classical
  let m := menu G u p a e
  let w := point G.form m r
  let t := labelAt e w
  let q := Graph.assign u p (u a) t
  change q = p ∨ potential G u r q < potential G u r p
  have hw : w ∈ maxima G.form m r := min'_mem _ _
  have hwopt := (mem_filter.mp hw).1
  have hmax := (mem_filter.mp hw).2
  have hzero : 0 ∈ m.options := by simp [m, menu]
  have hlocal (j : ℕ) (hj : j ∈ m.options) :
      (G.localLine u p (u a) (labelAt e j)).v r ≤ (G.localLine u p (u a) t).v r := by
    have h := hmax j hj
    change G.score r (Graph.assign u p (u a) (labelAt e j)) ≤ G.score r q at h
    rw [score_assign] at h
    dsimp [q] at h
    rw [score_assign] at h
    linarith
  have hnonneg : 0 ≤ (G.localLine u p (u a) t).v r := by
    simpa [local_empty G u p a e r he] using hlocal 0 hzero
  have hsource : (G.localLine u p (u a) (p a)).v r ≤ (G.localLine u p (u a) t).v r := by
    by_cases hs : p a ∈ targets G u p a
    · have hopt : (p a).val + 1 ∈ m.options := by
        exact mem_insert_of_mem (mem_image_of_mem _ hs)
      simpa only [labelAt_succ] using hlocal ((p a).val + 1) hopt
    · exact (local_nonadjacent G u p a (p a) r hr hs).trans hnonneg
  have hqual : G.score r p ≤ G.score r q := by
    rw [← assign_source u p a hp, score_assign]
    have hq := score_assign G u p a t r
    change G.score r q = _ at hq
    rw [hq]
    linarith
  rcases hqual.eq_or_lt with htie | himprove
  · by_cases hwzero : w = 0
    · have hte : t = e := by simp [t, hwzero]
      by_cases hs : p a ∈ remaining u p a
      · right
        apply potential_tie G u r htie.symm
        apply d_split u p a t hp
        unfold Graph.count
        have hprior := occupied_after u p a (p a)
        rw [assign_source u p a hp, insert_eq_of_mem hs] at hprior
        rw [hprior]
        change _ < (univ.image (Graph.assign u p (u a) t)).card
        rw [occupied_after, hte, card_insert_of_not_mem he]
        omega
      · left
        dsimp [q]
        rw [hte, hlifo hs, assign_source u p a hp]
    · have htmem : ∃ c ∈ targets G u p a, c.val + 1 = w := by
        exact mem_image.mp ((mem_insert.mp hwopt).resolve_left hwzero)
      obtain ⟨c, hc, hcw⟩ := htmem
      have htc : t = c := by simp [t, ← hcw]
      have hpos : 0 < (G.localLine u p (u a) t).v r := by
        by_contra hn
        have hz := le_antisymm (le_of_not_gt hn) hnonneg
        have hsame : (line G.form m 0).v r = (line G.form m w).v r := by
          change G.score r (Graph.assign u p (u a) (labelAt e 0)) = G.score r q
          rw [score_assign, labelAt_zero, local_empty G u p a e r he]
          change _ = G.score r (Graph.assign u p (u a) t)
          rw [score_assign, hz]
        have h0max : 0 ∈ maxima G.form m r := mem_filter.mpr ⟨hzero, fun j hj =>
          (hmax j hj).trans hsame.ge⟩
        exact hwzero (Nat.eq_zero_of_le_zero (min'_le _ _ h0max))
      have heq : (G.localLine u p (u a) (p a)).v r = (G.localLine u p (u a) t).v r := by
        have h1 := score_assign G u p a (p a) r
        rw [assign_source u p a hp, htie] at h1
        have h2 := score_assign G u p a t r
        change G.score r q = _ at h2
        linarith
      have hs : p a ∈ targets G u p a := by
        by_contra hs
        have hn := local_nonadjacent G u p a (p a) r hr hs
        rw [heq] at hn
        linarith
      have hsopt : (p a).val + 1 ∈ m.options := mem_insert_of_mem (mem_image_of_mem _ hs)
      have hsame : (line G.form m ((p a).val + 1)).v r = (line G.form m w).v r := by
        change G.score r (Graph.assign u p (u a) (labelAt e ((p a).val + 1))) = G.score r q
        simpa [assign_source u p a hp] using htie
      have hsmax : (p a).val + 1 ∈ maxima G.form m r := mem_filter.mpr ⟨hsopt,
        fun j hj => (hmax j hj).trans hsame.ge⟩
      have hle : t ≤ p a := by
        have hidx : w ≤ (p a).val + 1 := min'_le _ _ hsmax
        rw [htc]
        rw [← hcw] at hidx
        exact Fin.le_iff_val_le_val.mpr (by omega)
      rcases hle.eq_or_lt with ht | ht
      · left
        exact (congrArg (Graph.assign u p (u a)) ht).trans (assign_source u p a hp)
      · right
        apply potential_tie G u r htie.symm
        apply d_switch u p a t hp
        · unfold Graph.count
          have hprior := occupied_after u p a (p a)
          rw [assign_source u p a hp, insert_eq_of_mem (target_occupied G u p a (p a) hs)] at hprior
          rw [hprior]
          change _ = (univ.image (Graph.assign u p (u a) t)).card
          rw [occupied_after, htc, insert_eq_of_mem (target_occupied G u p a c hc)]
        · exact ht
  · exact Or.inr (potential_gain G u r p a t hp himprove)

private theorem localVisit_spends {n : ℕ} (G : Weighted n) (u : Part n) (a : Fin n)
    (state : LocalState n) (r : ℝ) (hr : 0 ≤ r) (hp : Graph.respects u state.part) :
    let next := (localVisit G u a state).run (G.atReal r)
    Graph.respects u next.part ∧ (next ≠ state → potential G u r next.part < potential G u r state.part) := by
  cases hf : prepareFree u a state with
  | nil => simpa [localVisit, hf, Plan.run] using hp
  | cons empty tail =>
    by_cases he : empty ∈ remaining u state.part a
    · simpa [localVisit, hf, he, Plan.run] using hp
    have hlifo : state.part a ∉ remaining u state.part a → empty = state.part a := by
      intro hs
      have hh := hf
      rw [prepareFree, if_neg hs] at hh
      exact (List.cons.inj hh).1.symm
    let p := (visit G u state.part a empty).run (G.atReal r)
    have hres : Graph.respects u p := visit_respects G u state.part a empty hp _
    have hmove : p = state.part ∨ potential G u r p < potential G u r state.part :=
      visit_spends G u state.part a empty r hr hp he hlifo
    let movedState : LocalState n := ⟨p, if p a = empty then tail else empty :: tail, true⟩
    have hstep : (localVisit G u a state).run (G.atReal r) =
        if p = state.part then state else movedState := by
      simp only [localVisit, hf, if_neg he, Plan.run_bind]
      change (if p = state.part then Plan.done state else Plan.done movedState).run (G.atReal r) = _
      split <;> rfl
    dsimp only
    rw [hstep]
    by_cases hs : p = state.part
    · rw [if_pos hs]
      exact ⟨hp, fun h => (h rfl).elim⟩
    · rw [if_neg hs]
      exact ⟨hres, fun _ => hmove.resolve_left hs⟩

theorem orderedVisit_spends {n : ℕ} (G : Weighted n) (u : Part n) (order : List (Fin n))
    (cursor : ℕ) (state : LocalState n) (r : ℝ) (hr : 0 ≤ r)
    (hp : Graph.respects u state.part) :
    let next := (orderedVisit G u order cursor state).run (G.atReal r)
    Graph.respects u next.part ∧ (next ≠ state → potential G u r next.part < potential G u r state.part) := by
  unfold orderedVisit
  split
  · simpa [Plan.run] using hp
  · exact localVisit_spends G u _ state r hr hp

end Louvain.MassFlow

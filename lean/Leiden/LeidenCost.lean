import LeidenTermination

namespace Louvain.Leiden
open Finset
variable {n : ℕ} {σ α β : Type} (A : Support n) (order : Order σ n)

namespace Proc
def replayBy (c : Decision n → Part n) : Proc n α → α
  | .ret x => x
  | .select d k => replayBy c (k (c d))
def entries (c : Decision n → Part n) : Proc n α → ℕ
  | .ret _ => 0
  | .select d k => d.entries.length + entries c (k (c d))
theorem entries_bind (c : Decision n → Part n) (p : Proc n α) (k : α → Proc n β) :
    entries c (p.bind k) = entries c p + entries c (k (replayBy c p)) := by
  induction p with
  | ret => simp [entries,replayBy,bind]
  | select d k ih => simp [entries,replayBy,bind,ih,Nat.add_assoc]
end Proc

theorem neighbors_le (ph : Phase) (u p : Part n) (v : Fin n) :
    (neighbors A order ph u p v).length ≤ n := by
  apply (order.adjacent_perm ..).length_eq.le.trans
  exact (List.length_filter_le ..).trans (vertices_le u)
theorem moveOffers_le (u p : Part n) (v : Fin n) : (moveOffers A order u p v).length ≤ n+1 := by
  have hl := firsts_length ((neighbors A order .move u p v).map p)
  simp only [List.length_map] at hl
  have hn := neighbors_le A order .move u p v
  simp only [moveOffers,List.length_map]
  split
  · simp only [List.length_append]
    cases (List.finRange n).find? (fun t => !((List.finRange n).any (fun x => p x == t))) <;>
      simp only [Option.toList, List.length_nil,List.length_cons] <;> omega
  · omega

variable (choose : Decision n → Part n)
theorem move_cost (fuel : ℕ) (u p : Part n) (queue : List (Fin n)) :
    Proc.entries choose (moveQueue A order u fuel p queue) ≤ fuel * (n+2) := by
  induction fuel generalizing p queue with
  | zero => simp [moveQueue,Proc.entries]
  | succ fuel ih =>
    cases queue with
    | nil => simp [moveQueue,Proc.entries]
    | cons v rest =>
      simp only [moveQueue,Proc.entries,Decision.entries,List.length_cons,List.length_map,Nat.succ_mul]
      apply Nat.le_trans (Nat.add_le_add_left (ih _ _) _)
      have hm := moveOffers_le A order u p v
      omega

theorem refineVisit_cost (u coarse p : Part n) (v : Fin n) :
    Proc.entries choose (refineVisit A order u coarse p v) ≤ n+1 := by
  simp only [refineVisit]
  split
  · simp [Proc.entries]
  · simp only [Proc.entries,Decision.entries,List.length_append,List.length_reverse,List.length_map,
      List.length_cons,List.length_nil,Nat.add_zero]
    have h := firsts_length (((neighbors A order .refine u p v).filter
      (fun t => coarse t == coarse v)).map p)
    simp only [List.length_map] at h
    have hl := List.length_filter_le (fun t => coarse t == coarse v) (neighbors A order .refine u p v)
    have hn := neighbors_le A order .refine u p v
    omega

theorem refine_cost (u coarse p : Part n) (visits : List (Fin n)) :
    Proc.entries choose (refinePass A order u coarse visits p) ≤ visits.length*(n+1) := by
  induction visits generalizing p with
  | nil => simp [refinePass,Proc.entries]
  | cons v vs ih =>
    rw [refinePass,Proc.entries_bind,List.length_cons,Nat.succ_mul,Nat.add_comm (vs.length*(n+1))]
    exact Nat.add_le_add (refineVisit_cost ..) (ih _)

def levelBound (n : ℕ) := localFuel n * (n+2) + n*(n+1)
theorem level_cost (u p : Part n) (s : σ) :
    Proc.entries choose (levelStep A order u p s) ≤ levelBound n := by
  simp only [levelStep,Proc.entries_bind,Proc.entries,Nat.add_zero]
  apply Nat.add_le_add (move_cost ..)
  apply (refine_cost ..).trans
  exact Nat.mul_le_mul_right _ ((order.perm ..).length_eq.le.trans (vertices_le u))
theorem levels_cost (fuel : ℕ) (u p : Part n) (s : σ) :
    Proc.entries choose (levels A order fuel u p s) ≤ fuel * levelBound n := by
  induction fuel generalizing u p s with
  | zero => simp [levels,Proc.entries]
  | succ fuel ih =>
    simp only [levels,Proc.entries_bind,Nat.succ_mul]
    rw [Nat.add_comm (fuel*levelBound n)]
    apply Nat.add_le_add (level_cost ..)
    split
    · apply ih
    · simp [Proc.entries]
theorem iterate_cost (iters : ℕ) (p : Part n) (s : σ) :
    Proc.entries choose (iterate A order iters p s) ≤ iters*(n*levelBound n) := by
  induction iters generalizing p s with
  | zero => simp [iterate,Proc.entries]
  | succ t ih =>
    simp only [iterate,Proc.entries_bind,Nat.succ_mul]
    rw [Nat.add_comm (t*(n*levelBound n))]
    exact Nat.add_le_add (levels_cost ..) (ih _ _)

/-- Number of actual option entries in the two point/right runs at each
visited boundary. The recursion follows the production-independent formal
collector's first future overtake and termination condition. -/
def scanWork (p : Proc n α) : ℕ → ℚ → ℕ
  | 0, _ => 0
  | fuel+1, x =>
    let cuts := ((Proc.compile A p).trace (form A) x).2
    Proc.entries (fun d => (d.atIdx (pointQ (form A) (d.menu A) x)).1) p +
    Proc.entries (fun d => (d.atIdx (right (form A) (d.menu A) x)).1) p +
    if h : cuts.Nonempty then scanWork p fuel (cuts.min' h) else 0

theorem scanWork_le (p : Proc n α) (bound : ℕ) (hbound : ∀ c, Proc.entries c p ≤ bound)
    (fuel : ℕ) (x : ℚ) : scanWork A p fuel x ≤ 2*bound*fuel := by
  induction fuel generalizing x with
  | zero => simp [scanWork]
  | succ t ih =>
    simp only [scanWork,Nat.mul_succ]
    have h1 := hbound (fun d => (d.atIdx (pointQ (form A) (d.menu A) x)).1)
    have h2 := hbound (fun d => (d.atIdx (right (form A) (d.menu A) x)).1)
    split
    · rename_i h; have hr := ih (((Proc.compile A p).trace (form A) x).2.min' h); omega
    · omega

def alphabet (n : ℕ) := 2*(n*n+1)*((n*n)*(n*n)+1)
theorem alphabet_eq : Fintype.card (Code n) = alphabet n := by
  simp [alphabet,Code]; ring
theorem leiden_polynomial (s : σ) (p : Part n) (iters : ℕ) :
    scanWork A (iterate A order iters p s) (Fintype.card (Code n)*Fintype.card (Code n)+1) 0 ≤
      2 * (iters*(n*((((alphabet n+1)*(n+1))*(n+2)) + n*(n+1)))) *
        (alphabet n * alphabet n + 1) := by
  have h := scanWork_le A (iterate A order iters p s) _ (fun c => iterate_cost A order c iters p s)
      (Fintype.card (Code n)*Fintype.card (Code n)+1) 0
  simpa only [localFuel,levelBound,alphabet_eq] using h

#print axioms leiden_polynomial
end Louvain.Leiden

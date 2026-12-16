import LeidenDecisions
import Mathlib.Data.List.Dedup

namespace Louvain.Leiden
open Finset
variable {n : ℕ}
abbrev V (n : ℕ) := Fin n

/-- A schedule fixes the seed-driven vertex shuffle and the encounter order
of the adjacency traversal. The latter may depend on the current membership.
Both operations are permutations of their discrete inputs. -/
structure Order (σ : Type) (n : ℕ) where
  shuffle : σ → List (V n) → List (V n) × σ
  perm : ∀ s xs, (shuffle s xs).1.Perm xs
  adjacent : Phase → Part n → Part n → V n → List (V n) → List (V n)
  adjacent_perm : ∀ ph u p v xs, (adjacent ph u p v xs).Perm xs

def ascending (n : ℕ) : Order Unit n where
  shuffle := fun s xs => (xs,s)
  perm := fun _ _ => .refl _
  adjacent := fun _ _ _ _ xs => xs
  adjacent_perm := fun _ _ _ _ _ => .refl _

def vertices (u : Part n) := (List.finRange n).filter (fun v => u v == v)
def countGroups (p : Part n) := ((List.finRange n).map p).eraseDups.length
def firsts {α : Type} [DecidableEq α] (l : List α) := l.reverse.dedup.reverse
theorem firsts_length {α : Type} [DecidableEq α] (l : List α) : (firsts l).length ≤ l.length := by
  simpa [firsts] using (List.dedup_sublist l.reverse).length_le
def connected (A : Support n) (u : Part n) (v t : V n) :=
  (List.finRange n).any (fun x => u x == v &&
    (List.finRange n).any (fun y => u y == t && (A x y || A y x)))
def replaceBlock (u p : Part n) (v target : V n) : Part n :=
  fun x => if u x = v then target else p x

variable {σ : Type} (A : Support n) (order : Order σ n)
def neighbors (ph : Phase) (u p : Part n) (v : V n) :=
  order.adjacent ph u p v ((vertices u).filter (connected A u v))

def moveOffers (u p : Part n) (v : V n) : List (Part n) :=
  let labels := firsts ((neighbors A order .move u p v).map p)
  let empty := (List.finRange n).find? (fun t => !((List.finRange n).any (fun x => p x == t)))
  let canSplit := (vertices u).any (fun x => x != v && p x == p v)
  let all := if canSplit then labels ++ empty.toList else labels
  all.map (replaceBlock u p v)

/-- Unstable neighbors outside the new community re-enter the queue.
Each original vertex represents at most one unit. -/
def requeue (u q : Part n) (v : V n) (rest : List (V n)) :=
  (rest ++ ((neighbors A order .move u q v).filter (fun t => q t != q v && !rest.contains t))).take n

structure LocalResult (n : ℕ) where
  labels : Part n
  pending : List (V n)

def moveQueue (u : Part n) : ℕ → Part n → List (V n) → Proc n (LocalResult n)
  | 0, p, queue => .ret ⟨p,queue⟩
  | _+1, p, [] => .ret ⟨p,[]⟩
  | fuel+1, p, v::rest =>
    .select ⟨.move,p,moveOffers A order u p v⟩ fun q =>
      moveQueue u fuel q (if q = p then rest else requeue A order u q v rest)

noncomputable def rank (p : Part n) (r : ℝ) :=
  (univ.filter (fun c : Code n => score A p r < (form A c).v r)).card

theorem rank_drops {p q : Part n} {r : ℝ} (h : score A p r < score A q r) :
    rank A q r < rank A p r := by
  apply card_lt_card; apply Finset.ssubset_iff_subset_ne.mpr
  constructor
  · intro c hc; exact mem_filter.mpr ⟨mem_univ _, h.trans (mem_filter.mp hc).2⟩
  · intro eq
    have hc : code A q false ∈ univ.filter (fun c : Code n => score A p r < (form A c).v r) := by
      apply mem_filter.mpr; exact ⟨mem_univ _,by simpa [eval_code] using h⟩
    rw [← eq] at hc
    simpa [eval_code] using (mem_filter.mp hc).2

def localFuel (n : ℕ) := (Fintype.card (Code n) + 1) * (n+1)

/-- The cutoff is a proved termination bound. A move strictly increases the
RB score; every visit without a move removes one queued vertex. -/
theorem queue_finishes (u p : Part n) (queue : List (V n)) (r : ℝ) (fuel : ℕ)
    (h : rank A p r * (n+1) + queue.length ≤ fuel) :
    (Proc.eval A r (moveQueue A order u fuel p queue)).pending = [] := by
  induction fuel generalizing p queue with
  | zero =>
    have hq : queue.length = 0 := by omega
    simpa [moveQueue,Proc.eval] using List.length_eq_zero_iff.mp hq
  | succ fuel ih =>
    cases queue with
    | nil => rfl
    | cons v rest =>
      let d : Decision n := ⟨.move,p,moveOffers A order u p v⟩
      let q := (d.atIdx (bestAt A d r)).1
      change (Proc.eval A r (moveQueue A order u fuel q
        (if q = p then rest else requeue A order u q v rest))).pending = []
      by_cases he : q = p
      · rw [if_pos he,he]; apply ih
        simp only [List.length_cons] at h; omega
      · rw [if_neg he]; apply ih
        have hd := rank_drops A (move_rises A p (moveOffers A order u p v) r he)
        have hm := Nat.mul_le_mul_right (n+1) hd
        change (rank A q r + 1) * (n+1) ≤ rank A p r * (n+1) at hm
        rw [Nat.add_mul,one_mul] at hm
        have hl : (requeue A order u q v rest).length ≤ n := by
          simp [requeue,List.length_take]
        simp only [List.length_cons] at h
        omega

theorem localFuel_suffices (u p : Part n) (queue : List (V n)) (r : ℝ) (h : queue.length ≤ n) :
    (Proc.eval A r (moveQueue A order u (localFuel n) p queue)).pending = [] := by
  apply queue_finishes
  have hr : rank A p r ≤ Fintype.card (Code n) := (card_filter_le _ _).trans_eq card_univ
  have hm := Nat.mul_le_mul_right (n+1) hr
  unfold localFuel; rw [Nat.add_mul,one_mul]; omega

/-- The successive refined labels start at individual current-level units.
Only a singleton unit can merge. Its target must be adjacent and contained
in the same coarse community. -/
def refineVisit (u coarse p : Part n) (v : V n) : Proc n (Part n) :=
  if (vertices u).any (fun t => t != v && p t == p v) then .ret p
  else
    let restricted := (neighbors A order .refine u p v).filter (fun t => coarse t == coarse v)
    let labels := firsts (restricted.map p)
    .select ⟨.refine,p,labels.map (replaceBlock u p v)⟩ Proc.ret

def refinePass (u coarse : Part n) : List (V n) → Part n → Proc n (Part n)
  | [], p => .ret p
  | v::rest, p => (refineVisit A order u coarse p v).bind (refinePass u coarse rest)

/-- Contract the refined blocks and inherit the coarse community of each
original vertex. All subsequent scores still use the original vertices. -/
def levelStep (u p : Part n) (seed : σ) : Proc n (Part n × Part n × σ) :=
    let (first,s) := order.shuffle seed (vertices u)
    (moveQueue A order u (localFuel n) p first).bind fun m =>
      let coarse := Graph.canon m.labels
      let (second,t) := order.shuffle s (vertices u)
      (refinePass A order u coarse second u).bind fun fine =>
        .ret (Graph.canon fine,coarse,t)

def continueLevel (u fine coarse : Part n) : Prop :=
  (vertices fine).length < (vertices u).length ∧ countGroups coarse < (vertices u).length
instance (u fine coarse : Part n) : Decidable (continueLevel u fine coarse) :=
  inferInstanceAs (Decidable (_ ∧ _))

def levels : ℕ → Part n → Part n → σ → Proc n (Part n × σ)
  | 0, _, p, seed => .ret (p,seed)
  | fuel+1, u, p, seed => (levelStep A order u p seed).bind fun (fine,coarse,t) =>
      if continueLevel u fine coarse then levels fuel fine coarse t else .ret (coarse,t)

def iterate : ℕ → Part n → σ → Proc n (Part n)
  | 0, p, _ => .ret (Graph.canon p)
  | it+1, p, seed => (levels A order n id p seed).bind fun (q,s) => iterate it q s

noncomputable def atResolution (initial : Part n) (seed : σ) (iters : ℕ) (r : ℝ) :=
  Proc.eval A r (iterate A order iters initial seed)
def enumerate (initial : Part n) (seed : σ) (iters : ℕ) : Finset (Part n) :=
  Plan.enumerate (form A) (Proc.compile A (iterate A order iters initial seed))

/-- Every reported raw partition occurs at a real resolution and each real
resolution is covered. The collector executes exact points and right limits. -/
theorem leiden_enumeration_exact (initial p : Part n) (seed : σ) (iters : ℕ) :
    p ∈ enumerate A order initial seed iters ↔
      ∃ r : ℝ, 0 ≤ r ∧ atResolution A order initial seed iters r = p := by
  unfold enumerate atResolution
  rw [Plan.enumerate_exact]
  simp only [Proc.compile_correct]

#print axioms leiden_enumeration_exact
#print axioms queue_finishes
end Louvain.Leiden

import LeidenScore

namespace Louvain.Leiden
open Finset
variable {n : ℕ} (A : Support n)

/-- A local move chooses the first maximizer and requires gain > tolerance.
A singleton merge chooses the last maximizer and accepts gain zero. -/
inductive Phase where | move | refine deriving DecidableEq
structure Decision (n : ℕ) where
  phase : Phase
  stay : Part n
  offers : List (Part n)

def Decision.entries (d : Decision n) : List (Part n × Bool) :=
  match d.phase with
  | .move => (d.stay,true) :: d.offers.map (fun q => (q,false))
  | .refine => d.offers.reverse.map (fun q => (q,false)) ++ [(d.stay,false)]

def Decision.atIdx (d : Decision n) (i : ℕ) := d.entries.getD i (d.stay,false)
def Decision.indices (d : Decision n) := range d.entries.length
theorem Decision.zero_mem (d : Decision n) : 0 ∈ d.indices := by
  cases d with | mk ph p l => cases ph <;> simp [Decision.indices,Decision.entries]
def Decision.menu (d : Decision n) : Menu (Code n) where
  options := d.indices
  nonempty := ⟨0,d.zero_mem⟩
  form i := code A (d.atIdx i).1 (d.atIdx i).2

/-- Direct real-resolution semantics: optimize true RB quality with the
prescribed fallback offset, resolving ties by encounter order. -/
noncomputable def utility (c : Part n × Bool) (r : ℝ) :=
  score A c.1 r + if c.2 then (mass A : ℝ) * (tolerance : ℝ) else 0
noncomputable def bestAt (d : Decision n) (r : ℝ) :=
  (tops d.indices (fun i => utility A (d.atIdx i) r)).min' (tops_ne ⟨0,d.zero_mem⟩ _)
theorem menu_correct (d : Decision n) (r : ℝ) :
    point (form A) (d.menu A) r = bestAt A d r := by
  unfold point maxima bestAt line Decision.menu
  simp only [eval_code,utility]

theorem move_rises (p : Part n) (offers : List (Part n)) (r : ℝ) :
    let d : Decision n := ⟨.move,p,offers⟩
    let q := (d.atIdx (bestAt A d r)).1
    q ≠ p → score A p r < score A q r := by
  let d : Decision n := ⟨.move,p,offers⟩
  let b := bestAt A d r
  change (d.atIdx b).1 ≠ p → _
  intro hm
  have h0 : d.atIdx 0 = (p,true) := rfl
  have bne : b ≠ 0 := by intro h; apply hm; rw [h,h0]
  have hbest : b ∈ tops d.indices (fun i => utility A (d.atIdx i) r) := min'_mem _ _
  obtain ⟨hb, hmax⟩ := mem_filter.mp hbest
  have q0 := hmax 0 d.zero_mem
  have hstrict : utility A (d.atIdx 0) r < utility A (d.atIdx b) r := by
    apply lt_of_le_of_ne q0
    intro e
    have hz : 0 ∈ tops d.indices (fun i => utility A (d.atIdx i) r) :=
      mem_filter.mpr ⟨d.zero_mem,fun j hj => (hmax j hj).trans e.ge⟩
    have hle : b ≤ 0 := min'_le _ _ hz
    omega
  have hfalse : (d.atIdx b).2 = false := by
    cases he : b with
    | zero => exact (bne he).elim
    | succ k =>
      change ((offers.map (fun q => (q,false))).getD k (p,false)).2 = false
      by_cases hk : k < offers.length <;> simp [List.getD, List.getElem?_map, hk]
  rw [h0] at hstrict
  simp only [utility,hfalse, Bool.false_eq_true, ↓reduceIte, add_zero] at hstrict
  have htol : 0 ≤ (mass A : ℝ) * (tolerance : ℝ) := by
    unfold tolerance; positivity
  exact lt_of_le_of_lt (le_add_of_nonneg_right htol) hstrict

/-- Discrete algorithm control may depend on the graph, the seed, the current
partition and previous selected moves, but has no resolution argument. -/
inductive Proc (n : ℕ) (α : Type) where
  | ret (value : α)
  | select (d : Decision n) (next : Part n → Proc n α)

namespace Proc
variable {α β : Type}
def bind (p : Proc n α) (f : α → Proc n β) : Proc n β :=
  match p with
  | .ret a => f a
  | .select d k => .select d fun q => (k q).bind f
noncomputable def eval (r : ℝ) : Proc n α → α
  | .ret a => a
  | .select d k => eval r (k (d.atIdx (bestAt A d r)).1)
def compile : Proc n α → Plan (Code n) α
  | .ret a => .done a
  | .select d k => .ask (d.menu A) fun i => compile (k (d.atIdx i).1)
theorem compile_correct (p : Proc n α) (r : ℝ) :
    (compile A p).run (fun m => point (form A) m r) = eval A r p := by
  induction p with
  | ret => rfl
  | select d k ih => simp [compile,Plan.run,eval,menu_correct,ih]
@[simp] theorem eval_bind (p : Proc n α) (f : α → Proc n β) (r : ℝ) :
    eval A r (p.bind f) = eval A r (f (eval A r p)) := by
  induction p with
  | ret => rfl
  | select d k ih => simp [bind,eval,ih]
end Proc
end Louvain.Leiden

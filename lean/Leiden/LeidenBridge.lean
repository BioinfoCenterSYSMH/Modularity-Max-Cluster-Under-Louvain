import LeidenDecisions

namespace Louvain.Leiden
open Finset
variable {n : ℕ} {σ α : Type}

/-- A control state can contain the entire concrete queue, label recycling
stack, adjacency caches, random-generator state, and all temporary integers.
Only the two score operands read the real resolution. -/
inductive Instruction (n : ℕ) (σ α : Type) where
  | halt (out : α)
  | advance (next : σ)
  | compare (left right : Part n × Bool) (tieLeft : Bool) (onLeft onRight : σ)

abbrev Controller (n : ℕ) (σ α : Type) := σ → Instruction n σ α

variable (A : Support n)
def pairMenu (l r : Part n × Bool) (tieLeft : Bool) : Menu (Code n) where
  options := {0,1}
  nonempty := ⟨0,by simp⟩
  form i :=
    let entry := if ((i == 0) == tieLeft) then l else r
    code A entry.1 entry.2

private theorem pair_point_zero (m : Menu (Code n)) (hm : m.options = {0,1}) (r : ℝ) :
    point (form A) m r = 0 ↔ (line (form A) m 1).v r ≤ (line (form A) m 0).v r := by
  let b := point (form A) m r
  have hb : b ∈ maxima (form A) m r := min'_mem _ _
  have choice := (mem_filter.mp hb).2
  constructor
  · intro h; change b = 0 at h
    simpa [h] using choice 1 (by simp [hm])
  · intro h
    have hz : 0 ∈ maxima (form A) m r := by
      apply mem_filter.mpr; refine ⟨by simp [hm], ?_⟩
      intro j hj; rw [hm] at hj
      simp only [mem_insert,mem_singleton] at hj
      rcases hj with rfl | rfl
      · exact le_rfl
      · exact h
    exact Nat.le_zero.mp (min'_le _ _ hz)

theorem compare_correct (l h : Part n × Bool) (ties : Bool) (r : ℝ) :
    ((point (form A) (pairMenu A l h ties) r == 0) == ties) = true ↔
      (if ties then utility A h r ≤ utility A l r else utility A h r < utility A l r) := by
  have p := pair_point_zero A (pairMenu A l h ties) rfl r
  cases ties
  · simpa [line,pairMenu,eval_code,utility,not_le] using (not_congr p)
  · simpa [line,pairMenu,eval_code,utility] using p

namespace Controller
variable (ctl : Controller n σ α)
noncomputable def fixed (r : ℝ) : ℕ → σ → Option α
  | 0, _ => none
  | fuel+1, s => match ctl s with
    | .halt y => some y
    | .advance t => fixed r fuel t
    | .compare l h ties yes no =>
      let good := if ties then utility A h r ≤ utility A l r else utility A h r < utility A l r
      fixed r fuel (if good then yes else no)

def program : ℕ → σ → Plan (Code n) (Option α)
  | 0, _ => .done none
  | fuel+1, s => match ctl s with
    | .halt y => .done (some y)
    | .advance t => program fuel t
    | .compare l h ties yes no =>
      .ask (pairMenu A l h ties) fun i => program fuel (if ((i == 0) == ties) then yes else no)

theorem program_correct (r : ℝ) (fuel : ℕ) (s : σ) :
    (program A ctl fuel s).run (fun m => point (form A) m r) = fixed A ctl r fuel s := by
  induction fuel generalizing s with
  | zero => rfl
  | succ f ih =>
    cases he : ctl s with
    | halt => simp only [program,fixed,he,Plan.run]
    | advance s' => simpa only [program,fixed,he] using ih s'
    | compare l h ties yes no =>
      simp only [program,fixed,he,Plan.run,ih]
      rw [if_congr (compare_correct A l h ties r) rfl rfl]

/-- This bridge applies to any discrete bookkeeping implementation supplying
these comparisons. A common finite instruction budget discharges termination. -/
theorem enumerate_exact [DecidableEq α] (fuel : ℕ) (s : σ) (y : α) :
    some y ∈ Plan.enumerate (form A) (program A ctl fuel s) ↔
      ∃ r : ℝ, 0 ≤ r ∧ fixed A ctl r fuel s = some y := by
  rw [Plan.enumerate_exact]
  simp only [program_correct]

theorem fixed_extend (r : ℝ) (fuel extra : ℕ) (s : σ) {y : α}
    (doneAt : fixed A ctl r fuel s = some y) :
    fixed A ctl r (fuel+extra) s = some y := by
  induction fuel generalizing s with
  | zero => simp [fixed] at doneAt
  | succ f ih =>
    rw [Nat.succ_add]
    cases he : ctl s with
    | halt val => simpa only [fixed,he] using doneAt
    | advance t =>
      simp only [fixed,he] at doneAt ⊢
      exact ih _ doneAt
    | compare l h ties yes no =>
      simp only [fixed,he] at doneAt ⊢
      exact ih _ doneAt

/-- When every nonnegative resolution terminates within the supplied common
budget, the bridge captures the unrestricted halting outputs of a controller,
including seed and all hidden discrete state. -/
theorem enumerate_all_halting [DecidableEq α] (fuel : ℕ) (s : σ)
    (terminates : ∀ r : ℝ, 0 ≤ r → ∃ z, fixed A ctl r fuel s = some z) (y : α) :
    some y ∈ Plan.enumerate (form A) (program A ctl fuel s) ↔
      ∃ r : ℝ, 0 ≤ r ∧ ∃ time : ℕ, fixed A ctl r time s = some y := by
  rw [enumerate_exact]
  constructor
  · rintro ⟨r,hr,hy⟩; exact ⟨r,hr,fuel,hy⟩
  · rintro ⟨r,hr,t,hy⟩
    obtain ⟨z,hz⟩ := terminates r hr
    have a := fixed_extend A ctl r fuel t s hz
    have b := fixed_extend A ctl r t fuel s hy
    rw [Nat.add_comm t fuel,a] at b
    exact ⟨r,hr,hz.trans b⟩

#print axioms enumerate_all_halting
end Controller
end Louvain.Leiden

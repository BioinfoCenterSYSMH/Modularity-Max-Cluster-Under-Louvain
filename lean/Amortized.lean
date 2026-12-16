import MassPotential
import MassStackFlow
import MassLevelValidity
import SeuratRowCost
import SeuratCycle
import SeuratUnchanged

namespace Louvain.MassFlow
open MassRoots
open SeuratExact (OrderSource representatives compact)
open Cycle
variable {n : ℕ} {State : Type} (G : Weighted n)

theorem local_cost (u : Part n) (a : Fin n) (state : LocalState n) (r : ℝ) :
    menuEntries G (G.atReal r) (localVisit G u a state) ≤ rowCost G u a := by
  cases hf : prepareFree u a state with
  | nil => simp [localVisit, hf, menuEntries]
  | cons empty tail =>
    by_cases he : empty ∈ remaining u state.part a
    · simp [localVisit, hf, he, menuEntries]
    simp only [localVisit, hf, if_neg he, menuEntries_bind]
    split <;> simpa [visit, menuEntries] using row_bound G u state.part a empty

theorem one_cost (u : Part n) (xs : List (Fin n)) (c : ℕ) (state : LocalState n) (r : ℝ) :
    menuEntries G (G.atReal r) (orderedVisit G u xs c state) ≤ one (rowCost G u) xs c := by
  cases h : xs[c % xs.length]? with
  | none => simp [h, orderedVisit,one,menuEntries]
  | some a => simpa [h,orderedVisit,one] using local_cost G u a state r

/-- Charge one rotation after a change and the unused part of a rotation
after a stay. A rotation includes every contracted unit exactly once. -/
theorem loop_cost (u : Part n) (xs : List (Fin n)) (hxs : xs.Perm (representatives u))
    (fuel c stable : ℕ) (state : LocalState n) (r : ℝ) (hr : 0 ≤ r)
    (hp : Graph.respects u state.part) :
    let p := localLoop G u xs fuel c stable state
    menuEntries G (G.atReal r) p +
      (n+G.total)*potential G u r (p.run (G.atReal r)).part ≤
      (n+G.total)*potential G u r state.part + allowance (rowCost G u) xs c (xs.length-stable) := by
  induction fuel generalizing c stable state with
  | zero => simp [localLoop, Plan.run, menuEntries]
  | succ fuel ih =>
    by_cases done : xs.length ≤ stable
    · simp [localLoop, done, Plan.run, menuEntries]
    simp only [localLoop, if_neg done, menuEntries_bind, Plan.run_bind]
    let z := (orderedVisit G u xs c state).run (G.atReal r)
    have step := orderedVisit_spends G u xs c state r hr hp
    have paid := one_cost G u xs c state r
    have rest := ih (c+1) (if z = state then stable+1 else 1) z step.1
    have rem : xs.length - stable = (xs.length - (stable+1)) + 1 := by omega
    rw [rem,allowance]
    change menuEntries G (G.atReal r) (orderedVisit G u xs c state) +
      menuEntries G (G.atReal r) (localLoop G u xs fuel (c+1) (if z = state then stable+1 else 1) z)
      + _ ≤ _
    by_cases eq : z = state
    · simp only [if_pos eq,eq,if_true] at rest
      simp only [show (orderedVisit G u xs c state).run (G.atReal r) = state from eq, z, if_true]
      omega
    · have dec : potential G u r z.part < potential G u r state.part := step.2 eq
      have h := Nat.mul_le_mul_left (n+G.total) (Nat.succ_le_of_lt dec)
      rw [Nat.mul_succ] at h
      have remcost := (allowance_le (rowCost G u) xs (c+1) (xs.length-1)
        (Nat.sub_le _ _)).trans (row_total G u xs hxs)
      dsimp only at rest
      simp only [if_neg eq] at rest
      change menuEntries G (G.atReal r) (orderedVisit G u xs c state) +
        menuEntries G (G.atReal r) (localLoop G u xs fuel (c+1) (if z = state then stable+1 else 1) z) +
        (n+G.total)*potential G u r ((localLoop G u xs fuel (c+1)
           (if z = state then stable+1 else 1) z).run (G.atReal r)).part ≤ _
      rw [if_neg eq]
      omega

noncomputable def credit (r : ℝ) (p : Part n) :=
  (n+G.total)*(G.rank r p * (2*n+2))

def overhead := (n+G.total)*(2*n*(n+1)+1)

theorem phase_cost (rng : OrderSource State n) (u p : Part n) (s : State) (r : ℝ)
    (hr : 0 ≤ r) (hp : Graph.respects u p) :
    let plan := localPhase G rng u p s
    menuEntries G (G.atReal r) plan + credit G r (plan.run (G.atReal r)).1.1 ≤
      credit G r p + overhead G := by
  cases h : rng.next s (representatives u) with
  | mk order next =>
    have perm := rng.perm s (representatives u)
    rw [h] at perm
    let initial : LocalState n := ⟨p, initialFree order.length p, false⟩
    have a := loop_cost G u order perm (localFuel G) 0 0 initial r hr hp
    have b := (allowance_le (rowCost G u) order 0 (order.length-0)
      (Nat.sub_le _ _)).trans (row_total G u order perm)
    have d := Nat.mul_le_mul_left (n+G.total) (SeuratTie.d_bound u p)
    simp only [localPhase, h, menuEntries_bind, Plan.run_bind, Plan.run, menuEntries,
      Nat.add_zero, credit, compact_rank, overhead, Nat.mul_add, Nat.mul_one]
    simp only [initial, potential, Nat.mul_add, Nat.sub_zero] at a b
    simp only [Nat.mul_add, Nat.mul_one] at d
    omega
end Louvain.MassFlow

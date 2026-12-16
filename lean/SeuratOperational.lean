import SeuratSelection

namespace Louvain.SeedExecution
open MassFlow
open SeuratExact (OrderSource compact representatives)
open SeuratResult
variable {n : ℕ} {State : Type} (G : Weighted n) (rng : OrderSource State n)
  (r : ℝ) (hr : 0 ≤ r)

/-- The stopping rule is a full cycle without a further label change.
This relation refers to neither a search plan nor a local fuel limit. -/
def finishes (u p : Part n) (s : State) (hp : Graph.respects u p)
    (out : LocalResult n × State) : Prop :=
  let draw := rng.next s (representatives u)
  let init : ValidLocalState u := ⟨⟨p,initialFree draw.1.length p,false⟩,hp⟩
  ∃ z, Seurat.LocalQuiesces (step G u draw.1 r hr) draw.1.length 0 0 init z ∧
       out = ((compact z.state.1.part,z.state.1.changed),draw.2)

theorem phase_terminates (u p : Part n) (s : State) (hp : Graph.respects u p) :
    ∃ z, finishes G rng r hr u p s hp z := by
  obtain ⟨z,exec,_,he⟩ := (local_phase_quiesces G rng u p s r hr hp).2
  exact ⟨_,z,exec,he⟩

theorem phase_unique (u p : Part n) (s : State) (hp : Graph.respects u p)
    {a b : LocalResult n × State}
    (ha : finishes G rng r hr u p s hp a) (hb : finishes G rng r hr u p s hp b) : a=b := by
  obtain ⟨x,hx,rfl⟩ := ha
  obtain ⟨y,hy,rfl⟩ := hb
  rw [hx.unique hy]

noncomputable def phase (u p : Part n) (s : State) : LocalResult n × State := by
  classical
  exact if hp : Graph.respects u p then
    Classical.choose (phase_terminates G rng r hr u p s hp)
  else ((p,false),s)

theorem phase_agrees (u p : Part n) (s : State) (hp : Graph.respects u p) :
    phase G rng r hr u p s = (localPhase G rng u p s).run (G.atReal r) := by
  unfold phase
  rw [dif_pos hp]
  apply phase_unique G rng r hr u p s hp (Classical.choose_spec (phase_terminates G rng r hr u p s hp))
  obtain ⟨z,exec,_,he⟩ := (local_phase_quiesces G rng u p s r hr hp).2
  exact ⟨z,exec,he⟩

variable (refine : Bool)

/-- Descend on strict contraction only. No level budget enters this definition. -/
noncomputable def descend (u p : Part n) (s : State) : LocalResult n × State :=
  if Graph.count u ≤ 1 then ((p,false),s) else
  let a := phase G rng r hr u p s
  if _h : Graph.count a.1.1 < Graph.count u then
    let b := descend a.1.1 a.1.1 a.2
    if b.1.2 then
      if refine then
        let c := phase G rng r hr u b.1.1 b.2
        ((c.1.1,true),c.2)
      else ((b.1.1,true),b.2)
    else (a.1,b.2)
  else a
termination_by Graph.count u

theorem levels_agree (fuel : ℕ) (u p : Part n) (s : State)
    (hp : Graph.respects u p) (hb : ∀ i, (p i).val < Graph.count u)
    (sufficient : Graph.count u ≤ fuel) :
    descend G rng r hr refine u p s =
    (multilevel G rng refine fuel u p s).run (G.atReal r) := by
  induction fuel generalizing u p s with
  | zero =>
    have h : Graph.count u ≤ 1 := by omega
    rw [descend, if_pos h]
    rfl
  | succ fuel ih =>
    rw [descend]
    by_cases done : Graph.count u ≤ 1
    · simp [done, multilevel,Plan.run]
    simp only [if_neg done,phase_agrees G rng r hr u p s hp,multilevel,Plan.run_bind]
    have parent := local_phase_preserves_units G rng u p s r hp hb
    have range := local_phase_compacted G rng u p s r
    cases hl : (localPhase G rng u p s).run (G.atReal r) with
    | mk pair t =>
      obtain ⟨moved,did⟩ := pair
      simp only [hl] at parent range
      by_cases h : Graph.count moved < Graph.count u
      · simp only [dif_pos h,if_pos h,Plan.run_bind]
        rw [ih moved moved t (Graph.respects_self moved) range (by omega)]
        have valid := multilevel_preserves_level_input G rng refine r fuel
          moved moved t (Graph.respects_self moved) range
        cases hc : (multilevel G rng refine fuel moved moved t).run (G.atReal r) with
        | mk pair2 next =>
          obtain ⟨child,acted⟩ := pair2
          simp only [hc] at valid
          have respect : Graph.respects u child := fun i j h => valid.1 i j (parent i j h)
          cases acted
          · rfl
          · by_cases b : refine = true
            · simp only [if_true,if_pos b,phase_agrees G rng r hr u child next respect,
                Plan.run_bind,Plan.run]
            · simp only [if_true,if_neg b, Plan.run]
      · simp only [dif_neg h,if_neg h,Plan.run]

noncomputable def repeatPass : ℕ → Part n → State → Part n × State
  | 0,p,s => (p,s)
  | j+1,p,s =>
    let z := descend G rng r hr refine id p s
    if z.1.2 then repeatPass j z.1.1 z.2 else (z.1.1,z.2)

theorem passes_agree (i : ℕ) (p : Part n) (s : State) :
    repeatPass G rng r hr refine i p s =
    (iterations G rng refine i p s).run (G.atReal r) := by
  induction i generalizing p s with
  | zero => rfl
  | succ i ih =>
    have hi := singleton_input_valid p
    simp only [repeatPass, iterations,Plan.run_bind,
      levels_agree G rng r hr refine n id p s hi.1 hi.2 (singleton_count n).le]
    rcases (multilevel G rng refine n id p s).run (G.atReal r) with ⟨⟨q,b⟩,next⟩
    cases b <;> simp only [if_true,Bool.false_eq_true,if_false,Plan.run,ih]

/-- Restart winners are compared by their full real-valued objective.
The incumbent survives exact ties. -/
noncomputable def runStarts (I : ℕ) : ℕ → State → Option (Part n) → Part n
  | 0,_,best => Graph.canon (best.getD id)
  | s+1,state,best =>
    let z := repeatPass G rng r hr refine I id state
    match best with
    | none => runStarts I s z.2 (some z.1)
    | some b => runStarts I s z.2 (some (if G.score r b < G.score r z.1 then z.1 else b))

theorem keep_old (b p : Part n) :
    (if G.atReal r (incumbentMenu G b p) = 0 then b else p) =
      (if G.score r b < G.score r p then p else b) := by
  let m := incumbentMenu G b p
  let win := point G.form m r
  have member : win ∈ maxima G.form m r := Finset.min'_mem _ _
  have old : 0 ∈ m.options := by simp [m,incumbentMenu]
  have new : 1 ∈ m.options := by simp [m,incumbentMenu]
  change (if win=0 then b else p) = _
  by_cases better : G.score r b < G.score r p
  · have neq : win ≠ 0 := by
      intro hw
      rw [hw] at member
      have no := (Finset.mem_filter.mp member).2 1 new
      exact not_le_of_gt better no
    rw [if_neg neq,if_pos better]
  · have oldtop : 0 ∈ maxima G.form m r := by
      apply Finset.mem_filter.mpr
      refine ⟨old,?_⟩
      intro i hi
      have ei : i=0 ∨ i=1 := by simpa [m,incumbentMenu] using hi
      rcases ei with rfl|rfl
      · exact le_rfl
      · exact le_of_not_gt better
    have eq : win=0 := Nat.eq_zero_of_le_zero (Finset.min'_le _ _ oldtop)
    rw [if_pos eq,if_neg better]

theorem starts_agree (I S : ℕ) (s : State) (best : Option (Part n)) :
    runStarts G rng r hr refine I S s best =
      (restarts G rng refine I S s best).run (G.atReal r) := by
  induction S generalizing s best with
  | zero => rfl
  | succ S ih =>
    simp only [runStarts,restarts,passes_agree,Plan.run_bind]
    rcases (iterations G rng refine I id s).run (G.atReal r) with ⟨p,next⟩
    cases best with
    | none => exact ih next (some p)
    | some b =>
      simp only [Plan.run,keep_old]
      exact ih _ _

theorem direct_exact (c : Config n State) :
    rawAt G c r = runStarts G c.rng r hr c.refine c.iterations c.starts c.seed none :=
  (starts_agree G c.rng r hr c.refine c.iterations c.starts c.seed none).symm

theorem exact_table_execution (c : Config n State) (clip : Bool) (y : Row n) :
    SeuratIntervals.Covers (resultTable G c clip) r y ↔
      (clip = true → r ≤ 1) ∧ output G.original c
       (runStarts G c.rng r hr c.refine c.iterations c.starts c.seed none) = y := by
  rw [point_result,direct_exact G r hr c]
  simp [allowed,hr]

#print axioms direct_exact
#print axioms exact_table_execution
end Louvain.SeedExecution

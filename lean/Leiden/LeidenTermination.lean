import LeidenFlow

namespace Louvain.Leiden
variable {n : ℕ} {σ : Type} (A : Support n) (order : Order σ n)

def Refines (fine coarse : Part n) := ∀ x y, fine x = fine y → coarse x = coarse y

/-- Every allowed singleton merge preserves the coarse boundary. Vertices
v and t are in the same coarse community, and v names a current unit. -/
theorem constrained_merge_refines (u fine coarse : Part n) (v t : Fin n)
    (unitBelow : Refines u coarse) (fineBelow : Refines fine coarse)
    (hv : u v = v) (allowed : coarse t = coarse v) :
    Refines (replaceBlock u fine v (fine t)) coarse := by
  intro x y same
  have within (a : Fin n) (ha : u a = v) : coarse a = coarse t :=
    (unitBelow a v (ha.trans hv.symm)).trans allowed.symm
  by_cases hx : u x = v <;> by_cases hy : u y = v
  · exact (within x hx).trans (within y hy).symm
  · exact (within x hx).trans (fineBelow t y (by simpa [replaceBlock,hx,hy] using same))
  · exact (fineBelow x t (by simpa [replaceBlock,hx,hy] using same)).trans (within y hy).symm
  · exact fineBelow x y (by simpa [replaceBlock,hx,hy] using same)

theorem vertices_le (u : Part n) : (vertices u).length ≤ n := by
  simpa [vertices] using List.length_filter_le (fun v : Fin n => u v == v) (List.finRange n)

theorem canon_not_empty (hn : 0 < n) (u : Part n) : 0 < (vertices (Graph.canon u)).length := by
  let v : Fin n := ⟨0,hn⟩
  let a := Graph.canon u v
  have ham : a ∈ Finset.univ.filter (fun j => u j = u v) := Finset.min'_mem _ _
  have hfix : Graph.canon u a = a := (Graph.canon_same u a v).mpr (Finset.mem_filter.mp ham).2
  have hm : a ∈ vertices (Graph.canon u) := by simp [vertices,hfix]
  exact List.length_pos_iff.mpr (by intro h; rw [h] at hm; simp at hm)

theorem level_returns_units (hn : 0 < n) (u p : Part n) (s : σ) (r : ℝ) :
    0 < (vertices (Proc.eval A r (levelStep A order u p s)).1).length := by
  simp only [levelStep,Proc.eval_bind,Proc.eval]
  apply canon_not_empty hn

/-- Independent stopping rule: iterate levels until a real contraction is
impossible, with no artificial bound on the level count. -/
inductive Stops (r : ℝ) : Part n → Part n → σ → Part n × σ → Prop where
  | final {u p s fine coarse t} :
      Proc.eval A r (levelStep A order u p s) = (fine,coarse,t) →
      ¬ continueLevel u fine coarse → Stops r u p s (coarse,t)
  | more {u p s fine coarse t z} :
      Proc.eval A r (levelStep A order u p s) = (fine,coarse,t) →
      continueLevel u fine coarse → Stops r fine coarse t z → Stops r u p s z

theorem levels_finish (hn : 0 < n) (r : ℝ) (fuel : ℕ) (u p : Part n) (s : σ)
    (positive : 0 < (vertices u).length) (enough : (vertices u).length ≤ fuel) :
    Stops A order r u p s (Proc.eval A r (levels A order fuel u p s)) := by
  induction fuel generalizing u p s with
  | zero => omega
  | succ fuel ih =>
    obtain ⟨fine,coarse,t,he⟩ : ∃ fine coarse t,
        Proc.eval A r (levelStep A order u p s) = (fine,coarse,t) := by
      obtain ⟨fine,coarse,t⟩ := Proc.eval A r (levelStep A order u p s)
      exact ⟨_,_,_,rfl⟩
    simp only [levels,Proc.eval_bind,he]
    by_cases h : continueLevel u fine coarse
    · rw [if_pos h]; apply Stops.more he h
      have hf := level_returns_units A order hn u p s r
      rw [he] at hf
      have hlt := h.1
      exact ih fine coarse t hf (by omega)
    · rw [if_neg h]; exact Stops.final he h

theorem shuffled_queue_finishes (u p : Part n) (s : σ) (r : ℝ) :
    (Proc.eval A r (moveQueue A order u (localFuel n) p (order.shuffle s (vertices u)).1)).pending = [] :=
  localFuel_suffices A order u p _ r ((order.perm s _).length_eq.le.trans (vertices_le u))

#print axioms levels_finish

end Louvain.Leiden

import AutoProjection

namespace Louvain.Metered.AutoProjection

/-- Undirected sparse inputs can supply zero for an absent edge.
    The diagonal is discarded and only the ordered upper pair is read. -/
def fromUpper {n K : ℕ} (k : ℕ) (positive : 0 < k) (cap : k ≤ K)
    (upper : Fin n → Fin n → Fin (k + 1)) : Encoded n K where
  k := k
  pos := positive
  capped := cap
  code i j := if i = j then 0 else (upper (min i j) (max i j)).val
  bounded i j := by
    by_cases h : i = j
    · simp [h]
    · simp only [if_neg h]
      exact Nat.le_of_lt_succ (upper (min i j) (max i j)).isLt
  symmetric i j := by
    by_cases h : i = j
    · subst j
      rfl
    · simp only [if_neg h, if_neg (Ne.symm h), min_comm j i, max_comm j i]
  diagonal i := by simp

/-- One constant for every possible input-dependent choice of dictionary and
    edge codes. The work counted is the reference enumeration after encoding. -/
theorem upper_arithmetic_n14 (K : ℕ) :
    ∃ C : ℕ, ∀ (n k : ℕ) (pos : 0 < k) (cap : k ≤ K)
      (upper : Fin n → Fin n → Fin (k + 1)), 0 < n →
        (onGraph (fromUpper k pos cap upper).graph).steps ≤ C*n^14 := by
  obtain ⟨C, bound⟩ := arithmetic_n14 K
  exact ⟨C, fun n k pos cap upper hn => bound n (fromUpper k pos cap upper) hn⟩

/-- The scores table covers precisely the attainable partitions of the
    projected graph, even when the edge codes were obtained by approximation. -/
theorem upper_scores_exact {n K k : ℕ} (pos : 0 < k) (cap : k ≤ K)
    (upper : Fin n → Fin n → Fin (k + 1)) (p : Part n) (q : ℚ) :
    let g := (fromUpper k pos cap upper).graph
    (p,q) ∈ (onGraph g).val.scores ↔
      (∃ r : ℝ, 0 ≤ r ∧ g.Returns r id p) ∧ q = classical (input g) p := by
  exact scores_exact (fromUpper k pos cap upper) p q

end Louvain.Metered.AutoProjection

#print axioms Louvain.Metered.AutoProjection.upper_arithmetic_n14
#print axioms Louvain.Metered.AutoProjection.upper_scores_exact

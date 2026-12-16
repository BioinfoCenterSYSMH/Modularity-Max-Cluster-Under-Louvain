import SeuratOperational

namespace Louvain.SeuratResult
open MassFlow SeuratBounds Finset
variable {n k : ℕ} {State : Type}

/-- Number of positive off-diagonal matrix entries. Each undirected edge
contributes two entries, so a linear bound here is exactly the usual
linear-edge-count hypothesis up to a factor of two. -/
def arcs (g : Graph n) := ∑ i, (univ.filter fun j => 0 < g.weight i j).card

theorem total_from_arcs (g : Graph n) (C : ℕ) (h : ∀ i j, g.weight i j ≤ C) :
    g.total ≤ C * arcs g := by
  unfold Graph.total Graph.deg arcs
  rw [Finset.mul_sum]
  apply Finset.sum_le_sum
  intro i _
  calc
    _ ≤ ∑ j, if 0 < g.weight i j then C else 0 := by
       apply Finset.sum_le_sum
       intro j _
       split
       · exact h i j
       · omega
    _ = _ := by rw [← Finset.sum_filter]; simp [mul_comm]

theorem snn_sparse (g : SNN n k) (hk : 0 < k) (hn : 1 ≤ n)
    (c : Config n State) (hi : 1 ≤ c.iterations) (D : ℕ) (ha : arcs g.graph ≤ D*n) :
    let a := SNN.scale k * D
    menuCount (Weighted.degree g.graph) c false ≤
       96 * (c.starts * c.iterations * coeff a a a * n^8) ∧
    menuCount (Weighted.unitMass g.graph (SNN.scale k)) c true ≤
       192 * (c.starts * c.iterations * coeff a a 1 * n^8) := by
  have ht := (total_from_arcs g.graph (SNN.scale k) (g.edge_le hk)).trans
    (Nat.mul_le_mul_left (SNN.scale k) ha)
  rw [← mul_assoc] at ht
  exact sparse_paths g.graph _ _ hn c hi ht

/-- Bounded integer encodings need no reconstruction of neighbor lists.
The hypothesis is a bound on the stored graph, not an equivalence to any
different graph before approximation. -/
theorem encoded_dense (g : Graph n) (C U : ℕ) (hn : 1 ≤ n)
    (c : Config n State) (hi : 1 ≤ c.iterations) (h : ∀ i j, g.weight i j ≤ C) :
    menuCount (Weighted.degree g) c false ≤
       96 * (c.starts * c.iterations * coeff C C C * n^15) ∧
    menuCount (Weighted.unitMass g U) c true ≤
       192 * (c.starts * c.iterations * coeff C C 1 * n^11) := by
  have ht : g.total ≤ C * n^2 := by
    calc
      _ ≤ ∑ _i : Fin n, ∑ _j : Fin n, C :=
        sum_le_sum fun i _ => sum_le_sum fun j _ => h i j
      _ = _ := by simp; ring
  constructor
  · have b := actual_bound (Weighted.degree g) c.rng c.seed c.refine c.starts
      c.iterations (output g c) false
    simp only [Bool.false_eq_true, if_false, one_mul] at b
    exact b.trans (degree_dense _ _ _ hn hi ht)
  · have b := actual_bound (Weighted.unitMass g U) c.rng c.seed c.refine c.starts
      c.iterations (output g c) true
    simp only [if_true] at b
    exact b.trans ((Nat.mul_le_mul_left 2 (unit_dense _ _ _ _ hn hi ht)).trans_eq (by ring))

#print axioms snn_sparse
#print axioms encoded_dense
end Louvain.SeuratResult

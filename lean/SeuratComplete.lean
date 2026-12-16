import SeuratActual
import SeuratRaw
import SeuratSingleton
import MassCost

namespace Louvain.SeuratResult
open MassFlow MassRoots SeuratIntervals
open SeuratExact (OrderSource)
open SeuratOutput (group)
open Finset
variable {n k : ℕ} {State : Type}

/-- The exact optimizer returns canonical partitions. When the final count
exceeds the cap we still retain the raw partition. A cap of n is unrestricted.
An edgeless graph has undefined classical modularity. -/
abbrev Row (n : ℕ) := Part n × Option (Part n × Option ℚ)

structure Config (n : ℕ) (State : Type) where
  rng : OrderSource State n
  seed : State
  refine : Bool
  starts : ℕ
  iterations : ℕ
  merge : Bool
  draw : ℕ → ℕ
  cap : ℕ

def output (g : Graph n) (c : Config n State) (p : Part n) : Row n :=
  let q := group g c.merge c.draw p
  (p, if Graph.count q ≤ c.cap then some (q, classicalQ g q) else none)

def program (G : Weighted n) (c : Config n State) :=
  afterPlan G c.rng c.seed c.refine c.starts c.iterations (output G.original c)

noncomputable def rawAt (G : Weighted n) (c : Config n State) (r : ℝ) :=
  (exactPlan G c.rng c.seed c.refine c.starts c.iterations).run (G.atReal r)

def rows (G : Weighted n) (c : Config n State) : Table (Row n) :=
  table G.form (program G c) (attemptBudget G)

def throughOne (G : Weighted n) (c : Config n State) : Table (Row n) :=
  tableThrough G.form (program G c) (attemptBudget G) 1

theorem enough (G : Weighted n) :
    (Plan.above (Plan.roots G.form) 0).card < attemptBudget G :=
  (card_filter_le _ _).trans_lt (roots_card_le G)

theorem pointwise (G : Weighted n) (c : Config n State) (r : ℝ) :
    (program G c).run (G.atReal r) = output G.original c (rawAt G c r) := by
  simp only [program, afterPlan, Plan.run_bind, Plan.run, rawAt]

/-- The entire adaptive path, including singleton boundaries and the tail. -/
theorem rows_exact (G : Weighted n) (c : Config n State) (r : ℝ) :
    matchesAt (rows G c) r =
      if 0 ≤ r then [output G.original c (rawAt G c r)] else [] := by
  rw [rows,table_matches _ _ _ (enough G)]
  rw [← pointwise]
  rfl

theorem throughOne_exact (G : Weighted n) (c : Config n State) (r : ℝ) :
    matchesAt (throughOne G c) r =
      if 0 ≤ r ∧ r ≤ 1 then [output G.original c (rawAt G c r)] else [] := by
  rw [throughOne,tableThrough_matches _ _ _ (enough G) 1 (by decide),Rat.cast_one]
  rw [← pointwise]
  rfl

/-- Classical scores computed after singleton processing agree with scores
on the unscaled rational graph under either objective. -/
theorem score_returned (g : SNN n k) (hk : 0 < k) (c : Config n State) (p q : Part n)
    (v : Option ℚ) :
    (output g.graph c p).2 = some (q,v) ↔
      group g.graph c.merge c.draw p = q ∧ Graph.count q ≤ c.cap ∧ v = g.rawClassicalQ q := by
  simp only [output,g.classicalQ_raw hk]
  split
  · rename_i h
    simp only [Option.some.injEq, Prod.mk.injEq]
    constructor
    · rintro ⟨rfl,rfl⟩
      exact ⟨rfl,h,rfl⟩
    · rintro ⟨rfl,_,rfl⟩
      exact ⟨rfl,rfl⟩
  · rename_i h
    constructor
    · intro contra
      contradiction
    · rintro ⟨rfl,h',_⟩
      exact (h h').elim

def menuCount (G : Weighted n) (c : Config n State) (clip : Bool) : ℕ :=
  work G c.rng c.seed c.refine c.starts c.iterations (output G.original c) clip

theorem degree_path (g : SNN n k) (hk : 0 < k) (hn : 1 ≤ n)
    (c : Config n State) (hi : 1 ≤ c.iterations) :
    let G := Weighted.degree g.graph
    (∀ r : ℝ, matchesAt (rows G c) r =
      if 0 ≤ r then [output g.graph c (rawAt G c r)] else []) ∧
    (rows G c).length ≤ 2 * attemptBudget G ∧
    menuCount G c false ≤ 96 * (c.starts * c.iterations *
       SeuratBounds.coeff (SNN.scale k) (SNN.scale k) (SNN.scale k) * n^15) :=
  ⟨rows_exact _ c,table_length_le _ _ _,
   entries_degree_n15 _ _ _ _ _ _ g hk hn hi⟩

theorem unit_path (g : SNN n k) (hk : 0 < k) (hn : 1 ≤ n)
    (c : Config n State) (hi : 1 ≤ c.iterations) :
    let G := Weighted.unitMass g.graph (SNN.scale k)
    (∀ r : ℝ, matchesAt (throughOne G c) r =
      if 0 ≤ r ∧ r ≤ 1 then [output g.graph c (rawAt G c r)] else []) ∧
    (throughOne G c).length ≤ 2 * attemptBudget G + 1 ∧
    menuCount G c true ≤ 192 * (c.starts * c.iterations *
       SeuratBounds.coeff (SNN.scale k) (SNN.scale k) 1 * n^11) :=
  ⟨throughOne_exact _ c,tableThrough_length_le _ _ _ _,
   entries_unit_n11 _ _ _ _ _ _ g hk hn hi⟩

theorem sparse_paths (g : Graph n) (U D : ℕ) (hn : 1 ≤ n)
    (c : Config n State) (hi : 1 ≤ c.iterations) (ht : g.total ≤ D*n) :
    menuCount (Weighted.degree g) c false ≤ 96 * (c.starts * c.iterations *
       SeuratBounds.coeff D D D * n^8) ∧
    menuCount (Weighted.unitMass g U) c true ≤ 192 * (c.starts * c.iterations *
       SeuratBounds.coeff D D 1 * n^8) :=
  ⟨entries_degree_n8 _ _ _ _ _ _ g hn hi ht, entries_unit_n8 _ _ _ _ _ _ g U hn hi ht⟩

#print axioms degree_path
#print axioms unit_path
#print axioms sparse_paths
#print axioms score_returned
end Louvain.SeuratResult

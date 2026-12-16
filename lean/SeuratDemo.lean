import SeuratComplete

open Louvain Louvain.SeuratResult Louvain.SeuratIntervals
open Louvain.SeuratExact.JavaRandom (orderSource seedState)

private def setup (n seed : ℕ) (refine : Bool) : Config n ℕ where
  rng := orderSource
  seed := seedState seed
  refine := refine
  starts := 2
  iterations := 2
  merge := true
  draw := fun _ => 0
  cap := n

private def cycle : Graph 4 where
  weight i j := if (i.val + 1) % 4 = j.val ∨ (j.val + 1) % 4 = i.val then 1 else 0
  symm i j := by simp [or_comm]
  loopless i := by
    have hi := i.isLt
    have different : (i.val + 1) % 4 ≠ i.val := by omega
    simp [different]

private def pairGraph : Graph 2 where
  weight i j := if i = j then 0 else 1
  symm i j := by simp [eq_comm (a := i) (b := j)]
  loopless _ := by simp

private def emptyGraph : Graph 2 where
  weight _ _ := 0
  symm _ _ := rfl
  loopless _ := rfl

private abbrev View := List ℕ × Option (List ℕ × Option ℚ)

private def labels {n : ℕ} (p : Part n) : List ℕ :=
  (List.finRange n).map (fun i => (p i).val)

private def view {n : ℕ} (row : Row n) : View :=
  (labels row.1, row.2.map fun s => (labels s.1, s.2))

private def checked {α : Type} [BEq α] [Repr α] (name : String) (got expected : α) : IO Unit := do
  unless got == expected do
    throw (IO.userError s!"{name} expected {repr expected}, got {repr got}")
  IO.println s!"PASS {name}  {repr got}"
  (← IO.getStdout).flush

private def lookup {n : ℕ} (t : Table (Row n)) (r : ℚ) : List View :=
  (query t r).map view

private def kept (p : List ℕ) (q : Option ℚ) : List View :=
  [(p, some (p, q))]

/-- The two recipients first appear at cells 0 and 2. Cell 4 has equal
links to both. Cell 5 is connected to 0 with weight one and to 4 with
weight two. Its choice depends on the previous transfer of cell 4. -/
private def oneWay (u v : Fin 6) : ℕ :=
  if u = 4 ∧ (v = 0 ∨ v = 2) then 1 else
  if u = 5 ∧ v = 0 then 1 else
  if u = 5 ∧ v = 4 then 2 else 0

private def transferGraph : Graph 6 where
  weight i j := if i = j then 0 else oneWay i j + oneWay j i
  symm i j := by simp [eq_comm (a := i) (b := j), Nat.add_comm]
  loopless i := by simp

private def transferInput : Part 6 := fun i =>
  if i.val < 2 then 4 else if i.val < 4 then 2 else if i = 4 then 1 else 0

/-- A synthetic three-line comparison for the interval scanner alone.
The middle line wins only at one, where all three lines tie. -/
private def isolated : Plan Form ℕ :=
  .ask ⟨{0, 1, 2}, by simp, fun j =>
    if j = 0 then ⟨1, 1⟩ else if j = 1 then ⟨2, 2⟩ else ⟨0, 0⟩⟩ .done

def main : IO Unit := do
  let c := setup 2 4 false
  let g := Weighted.degree pairGraph
  let t := rows g c
  checked "degree, below domain" (lookup t (-1)) []
  checked "degree, zero" (lookup t 0) (kept [0,0] (some 0))
  checked "degree, below threshold" (lookup t (1999/1000)) (kept [0,0] (some 0))
  checked "degree, threshold" (lookup t 2) (kept [0,1] (some (-1/2)))
  checked "degree, tail" (lookup t 100) (kept [0,1] (some (-1/2)))
  checked "degree, retained raw above cap" (lookup (rows g {c with cap := 1}) 2)
    [([0,1], none)]
  let u := throughOne (Weighted.unitMass pairGraph 2) (setup 2 0 true)
  checked "unit masses, refinement, 1/4" (lookup u (1/4)) (kept [0,0] (some 0))
  checked "unit masses, refinement, 1/2" (lookup u (1/2)) (kept [0,1] (some (-1/2)))
  checked "unit masses, closed endpoint" (lookup u 1) (kept [0,1] (some (-1/2)))
  checked "unit masses, outside domain" (lookup u (1001/1000)) []
  let e := rows (Weighted.degree emptyGraph) c
  checked "edgeless, undefined classical Q" (lookup e 0) (kept [0,1] none)
  let ties := fun merge j =>
    labels (SeuratOutput.group transferGraph merge (fun _ => j) transferInput)
  checked "first tied recipient" (ties true 0) [0,0,2,2,0,0]
  checked "second tied recipient" (ties true 1) [0,0,2,2,2,2]
  checked "merged singleton label" (ties false 0) [0,0,2,2,4,4]
  let pointTable := table id isolated 4
  checked "isolated winner" (pointTable.map fun entry => (entry.1, entry.2))
    [(.single 0, 1), (.between 0 1, 1), (.single 1, 0), (.tail 1, 2)]
  let four := Weighted.degree cycle
  let runSeed := fun seed => (MassFlow.exactPlan four orderSource (seedState seed) false 1 1).run
    (fun m => pointQ four.form m 1)
  checked "four-cycle, seed 4 at one" (labels (runSeed 4)) [0,1,1,0]
  checked "four-cycle, seed 0 at one" (labels (runSeed 0)) [0,0,2,2]

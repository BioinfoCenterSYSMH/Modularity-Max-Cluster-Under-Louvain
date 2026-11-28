import LeidenCost
import LeidenBridge
import LeidenOutput
import LeidenGain

namespace Louvain.Leiden.Example

def pair : Support 2 := fun i j => i != j
def query (name : Phase) (x : ℚ) : Bool :=
  let p : Part 2 := id
  let all : Part 2 := fun _ => 0
  let d : Decision 2 := ⟨name,p,[all]⟩
  let result := (d.atIdx (pointQ (form pair) (d.menu pair) x)).1
  result 0 == result 1

def togetherAt (x : ℚ) : Bool :=
  let program := Proc.compile pair (iterate pair (ascending 2) 1 id ())
  let result := program.run (fun m => pointQ (form pair) m x)
  result 0 == result 1

/-- Independently solve the quality comparison for the graph of two cells
with one arc in each direction and no loops. Its unnormalized gain is 2-r. -/
def boundary : ℚ := 2 - tolerance

def checks : List (String × Bool) :=
  let outputs := enumerate pair (ascending 2) id () 1
  [("one group below the exact threshold", togetherAt (boundary-tolerance)),
   ("two groups at the threshold", !togetherAt boundary),
   ("two groups above the threshold", !togetherAt (boundary+tolerance)),
   ("strict local move rejects zero gain", !query .move 2),
   ("weak singleton refinement accepts zero gain", query .refine 2),
   ("full exact path contains both partitions", outputs.card == 2 &&
      decide ((id : Part 2) ∈ outputs) && decide ((fun _ => (0 : Fin 2)) ∈ outputs))]

end Louvain.Leiden.Example

#print axioms Louvain.Leiden.rb_move_gain
#print axioms Louvain.Leiden.rb_threshold_iff

def main : IO Unit := do
  for (label,ok) in Louvain.Leiden.Example.checks do
    if ok then IO.println s!"PASS: {label}"
    else throw (IO.userError s!"failed: {label}")

import Enumeration

/-!
# Exact resolution tables

The scanner records each rational boundary as its own row. The following row
is an open interval or an unbounded tail. Theorems about the list of matches
show that every real resolution in the domain has exactly one matching row,
even when the result at a boundary differs from both neighboring results.
-/

namespace Louvain.SeuratIntervals

variable {ι α : Type}

inductive Cell where
  | single (x : ℚ)
  | between (x t : ℚ)
  | tail (x : ℚ)
  deriving DecidableEq, Repr

abbrev Table (α : Type) := List (Cell × α)

/-- Use rational comparisons in queries and real comparisons in the specification. -/
def Cell.test {β : Type} [LinearOrder β] (embed : ℚ → β) (r : β) : Cell → Bool
  | .single x => decide (embed x = r)
  | .between x t => decide (embed x < r ∧ r < embed t)
  | .tail x => decide (embed x < r)

def select (test : Cell → Bool) : Table α → List α
  | [] => []
  | (c, a) :: rows =>
    if test c then a :: select test rows else select test rows

noncomputable def matchesAt (rows : Table α) (r : ℝ) : List α :=
  select (Cell.test (fun x => (x : ℝ)) r) rows

def Covers (rows : Table α) (r : ℝ) (y : α) : Prop := y ∈ matchesAt rows r

/-- Lookup needs only rational arithmetic and no equality operation on outputs. -/
def query (rows : Table α) (x : ℚ) : List α := select (Cell.test id x) rows

theorem query_eq (rows : Table α) (x : ℚ) : query rows x = matchesAt rows x := by
  have he : Cell.test id x = Cell.test (fun t => (t : ℝ)) (x : ℝ) := by
    funext c
    cases c <;> simp [Cell.test]
  exact congrArg (fun test => select test rows) he

variable (f : ι → Form) (p : Plan ι α)

/-- Only crossings encountered in the trace to the right of x are inspected. -/
def scan : ℕ → ℚ → Table α
  | 0, _ => []
  | fuel + 1, x =>
    let (a, s) := p.trace f x
    (.single x, p.run (fun m => pointQ f m x)) ::
      (if h : s.Nonempty then
        (.between x (s.min' h), a) :: scan fuel (s.min' h)
      else [(.tail x, a)])

def table (fuel : ℕ) : Table α := scan f p fuel 0

theorem scan_length_le (fuel : ℕ) (x : ℚ) :
    (scan f p fuel x).length ≤ 2 * fuel := by
  induction fuel generalizing x with
  | zero => simp [scan]
  | succ fuel ih =>
    simp only [scan]
    split
    · rename_i h
      have rec := ih ((p.trace f x).2.min' h)
      simp only [List.length_cons]
      omega
    · simp

theorem table_length_le (fuel : ℕ) : (table f p fuel).length ≤ 2 * fuel :=
  scan_length_le f p fuel 0

private theorem point_eq (x : ℚ) :
    p.run (fun m => pointQ f m x) = p.run (fun m => point f m x) := by
  congr 1
  funext m
  exact pointQ_eq f m x

/-- Stronger than membership. A result occurs exactly once at each r ≥ x. -/
theorem scan_matches [Fintype ι] (fuel : ℕ) (x : ℚ)
    (h : (Plan.above (Plan.roots f) x).card < fuel) (r : ℝ) :
    matchesAt (scan f p fuel x) r =
      if (x : ℝ) ≤ r then [p.run (fun m => point f m r)] else [] := by
  induction fuel generalizing x with
  | zero => omega
  | succ fuel ih =>
    let s := (p.trace f x).2
    let a := (p.trace f x).1
    change matchesAt ((.single x, p.run (fun m => pointQ f m x)) ::
      (if hn : s.Nonempty then
        (.between x (s.min' hn), a) :: scan f p fuel (s.min' hn)
      else [(.tail x, a)])) r = _
    rw [point_eq f p]
    by_cases hn : s.Nonempty
    · let t := s.min' hn
      have ht : t ∈ s := Finset.min'_mem _ _
      have hxt := Plan.trace_gt f p x t ht
      have hxt' : (x : ℝ) < (t : ℝ) := by exact_mod_cast hxt
      have hrank := Plan.drop_count (Plan.trace_roots f p x ht) hxt
      have rec := ih t (by omega : (Plan.above (Plan.roots f) t).card < fuel)
      have near (hx : (x : ℝ) < r) (hrt : r < (t : ℝ)) :
          p.run (fun m => point f m r) = a :=
        Plan.replay f p x r hx fun z hz =>
          hrt.trans_le (by exact_mod_cast s.min'_le z hz)
      rw [dif_pos hn]
      change matchesAt ((.single x, p.run (fun m => point f m x)) ::
        (.between x t, a) :: scan f p fuel t) r = _
      unfold matchesAt at rec ⊢
      simp only [select, Cell.test, decide_eq_true_eq, rec]
      rcases lt_trichotomy (x : ℝ) r with hx | hx | hx
      · by_cases hrt : r < (t : ℝ)
        · simp [hx, hx.ne, hx.le, hrt, not_le_of_gt hrt, near hx hrt]
        · simp [hx, hx.ne, hx.le, hrt, le_of_not_gt hrt]
      · subst r
        simp [not_le_of_gt hxt']
      · simp [hx.ne', not_lt_of_ge hx.le, not_le_of_gt hx, not_le_of_gt (hx.trans hxt')]
    · have near (hx : (x : ℝ) < r) : p.run (fun m => point f m r) = a :=
        Plan.replay f p x r hx fun z hz => (hn ⟨z, hz⟩).elim
      rw [dif_neg hn]
      rcases lt_trichotomy (x : ℝ) r with hx | hx | hx
      · simp [matchesAt, select, Cell.test, hx, hx.ne, hx.le, near hx]
      · subst r
        simp [matchesAt, select, Cell.test]
      · simp [matchesAt, select, Cell.test, hx.ne', not_lt_of_ge hx.le, not_le_of_gt hx]

theorem table_matches [Fintype ι] (fuel : ℕ)
    (h : (Plan.above (Plan.roots f) 0).card < fuel) (r : ℝ) :
    matchesAt (table f p fuel) r =
      if 0 ≤ r then [p.run (fun m => point f m r)] else [] := by
  simpa only [table, Rat.cast_zero] using scan_matches f p fuel 0 h r

theorem table_exact [Fintype ι] (fuel : ℕ)
    (h : (Plan.above (Plan.roots f) 0).card < fuel) (r : ℝ) (y : α) :
    Covers (table f p fuel) r y ↔ 0 ≤ r ∧ p.run (fun m => point f m r) = y := by
  unfold Covers
  rw [table_matches f p fuel h]
  split <;> simp_all [eq_comm]

/-- Membership in the list of rational query results has the same semantics
as the original exact point evaluator. -/
theorem query_exact [Fintype ι] (fuel : ℕ)
    (h : (Plan.above (Plan.roots f) 0).card < fuel) (x : ℚ) :
    query (table f p fuel) x =
      if 0 ≤ x then [p.run (fun m => pointQ f m x)] else [] := by
  rw [query_eq, table_matches f p fuel h, point_eq]
  simp

def Cell.left : Cell → ℚ
  | .single x | .between x _ | .tail x => x

def Cell.shorten (u : ℚ) : Cell → Cell
  | .single x => .single x
  | .between x t => .between x (min t u)
  | .tail x => .between x u

/-- Intersect a table with the open half-line below u. -/
def before (u : ℚ) : Table α → Table α
  | [] => []
  | (c, y) :: rows =>
    if c.left < u then (c.shorten u, y) :: before u rows else before u rows

theorem before_length_le (u : ℚ) (rows : Table α) :
    (before u rows).length ≤ rows.length := by
  induction rows with
  | nil => simp [before]
  | cons a rows ih =>
    rcases a with ⟨c, y⟩
    rw [before]
    split <;> simp only [List.length_cons] <;> omega

theorem before_matches (u : ℚ) (rows : Table α) (r : ℝ) :
    matchesAt (before u rows) r = if r < (u : ℝ) then matchesAt rows r else [] := by
  unfold matchesAt
  induction rows with
  | nil => simp [before, select]
  | cons a rows ih =>
    rcases a with ⟨c, y⟩
    rw [before]
    by_cases hl : c.left < u
    · rw [if_pos hl]
      have hl' : (c.left : ℝ) < (u : ℝ) := by exact_mod_cast hl
      by_cases hr : r < (u : ℝ)
      · cases c <;> simp [select, Cell.shorten, Cell.test, ih, hr, lt_min_iff]
      · have hne : (c.left : ℝ) ≠ r := ne_of_lt (hl'.trans_le (le_of_not_gt hr))
        cases c <;> simp [Cell.left] at hne <;>
          simp [select, Cell.shorten, Cell.test, ih, hr, lt_min_iff, hne]
    · rw [if_neg hl, ih]
      by_cases hr : r < (u : ℝ)
      · have hl' : (u : ℝ) ≤ (c.left : ℝ) := by exact_mod_cast le_of_not_gt hl
        have hlt := hr.trans_le hl'
        cases c <;> simp [Cell.left] at hlt <;>
          simp [select, Cell.test, hr, hlt.ne', not_lt_of_ge hlt.le]
      · simp [hr]

/-- Clip at a rational upper endpoint. Reevaluate u separately to preserve ties. -/
def tableThrough (fuel : ℕ) (u : ℚ) : Table α :=
  before u (table f p fuel) ++ [(.single u, p.run (fun m => pointQ f m u))]

theorem tableThrough_length_le (fuel : ℕ) (u : ℚ) :
    (tableThrough f p fuel u).length ≤ 2 * fuel + 1 := by
  simp only [tableThrough, List.length_append, List.length_cons, List.length_nil]
  exact Nat.add_le_add_right
    ((before_length_le u (table f p fuel)).trans (table_length_le f p fuel)) 1

theorem matchesAt_append (xs ys : Table α) (r : ℝ) :
    matchesAt (xs ++ ys) r = matchesAt xs r ++ matchesAt ys r := by
  unfold matchesAt
  induction xs with
  | nil => simp [select]
  | cons a xs ih =>
    rcases a with ⟨c, y⟩
    simp only [List.cons_append, select, ih]
    split <;> rfl

theorem tableThrough_matches [Fintype ι] (fuel : ℕ)
    (h : (Plan.above (Plan.roots f) 0).card < fuel) (u : ℚ) (hu : 0 ≤ u) (r : ℝ) :
    matchesAt (tableThrough f p fuel u) r =
      if 0 ≤ r ∧ r ≤ (u : ℝ) then [p.run (fun m => point f m r)] else [] := by
  rw [tableThrough, matchesAt_append, before_matches, table_matches f p fuel h, point_eq]
  have h₀ : 0 ≤ (u : ℝ) := by exact_mod_cast hu
  rcases lt_trichotomy r (u : ℝ) with hr | hr | hr
  · simp [hr, hr.le, hr.ne', matchesAt, select, Cell.test]
  · subst r
    simp [h₀, matchesAt, select, Cell.test]
  · simp [not_lt_of_ge hr.le, not_le_of_gt hr, hr.ne, matchesAt, select, Cell.test]

theorem unit_table_exact [Fintype ι] (fuel : ℕ)
    (h : (Plan.above (Plan.roots f) 0).card < fuel) (r : ℝ) (y : α) :
    Covers (tableThrough f p fuel 1) r y ↔
      0 ≤ r ∧ r ≤ 1 ∧ p.run (fun m => point f m r) = y := by
  unfold Covers
  rw [tableThrough_matches f p fuel h 1 (by decide), Rat.cast_one]
  split
  · rename_i hr
    simp [hr.1, hr.2, eq_comm]
  · rename_i hr
    simp [← and_assoc, hr]

theorem unit_query_exact [Fintype ι] (fuel : ℕ)
    (h : (Plan.above (Plan.roots f) 0).card < fuel) (x : ℚ) :
    query (tableThrough f p fuel 1) x =
      if 0 ≤ x ∧ x ≤ 1 then [p.run (fun m => pointQ f m x)] else [] := by
  rw [query_eq, tableThrough_matches f p fuel h 1 (by decide), point_eq]
  have hle : (x : ℝ) ≤ 1 ↔ x ≤ 1 := by norm_cast
  simp [hle]

#print axioms table_matches
#print axioms table_exact
#print axioms table_length_le
#print axioms query_exact
#print axioms tableThrough_matches
#print axioms tableThrough_length_le
#print axioms unit_table_exact
#print axioms unit_query_exact

end Louvain.SeuratIntervals

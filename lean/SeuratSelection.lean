import SeuratComplete

namespace Louvain.SeuratResult
open SeuratIntervals SeuratOutput Finset
variable {n k : ℕ} {α State : Type}

/-- A finite rational test for the existence of a real in the piece. -/
def live : Cell → Bool
  | .between a b => decide (a < b)
  | _ => true

theorem live_iff (x : Cell) :
    live x = true ↔ ∃ r : ℝ, x.test (fun q => (q : ℝ)) r = true := by
  cases x with
  | single a => simp [live, Cell.test]
  | between a b =>
    simp only [live, Cell.test,decide_eq_true_eq]
    constructor
    · intro h
      exact exists_between (by exact_mod_cast h : (a : ℝ) < (b : ℝ))
    · rintro ⟨r,ha,hb⟩
      exact_mod_cast ha.trans hb
  | tail a =>
    simp only [live, Cell.test,decide_eq_true_eq, true_iff]
    exact exists_gt _

theorem selected (xs : Table α) (y : α) :
    y ∈ select live xs ↔ ∃ r : ℝ, Covers xs r y := by
  induction xs with
  | nil => simp [select,Covers,matchesAt]
  | cons row tail ih =>
    obtain ⟨x,a⟩ := row
    have mem (r : ℝ) : Covers ((x,a)::tail) r y ↔
        (x.test (fun q => (q : ℝ)) r = true ∧ y=a) ∨ Covers tail r y := by
      unfold Covers matchesAt
      simp only [select]
      split <;> simp_all
    simp only [select,mem,exists_or,exists_and_right,← live_iff,← ih]
    split <;> simp_all

/-- Output keys are complete partitions, so equality is checked on every cell.
Each partition occurs once in the set regardless of how many cells of the
resolution table carry that same output. -/
def kept (xs : Table (Row n)) : Finset (Part n × Option ℚ) :=
  ((select live xs).filterMap Prod.snd).toFinset

def resultTable (G : Weighted n) (c : Config n State) (clip : Bool) :=
  if clip then throughOne G c else rows G c

def allowed (clip : Bool) (r : ℝ) := 0 ≤ r ∧ (clip = true → r ≤ 1)

theorem point_result (G : Weighted n) (c : Config n State) (clip : Bool)
    (r : ℝ) (y : Row n) :
    Covers (resultTable G c clip) r y ↔ allowed clip r ∧ output G.original c (rawAt G c r) = y := by
  cases clip
  · simp only [Covers,resultTable,Bool.false_eq_true,if_false,rows_exact,allowed]
    split <;> simp_all [eq_comm]
  · simp only [Covers,resultTable,if_true,throughOne_exact,allowed]
    split <;> simp_all [eq_comm]

theorem kept_iff (G : Weighted n) (c : Config n State) (clip : Bool)
    (q : Part n) (v : Option ℚ) :
    (q,v) ∈ kept (resultTable G c clip) ↔
    (∃ r : ℝ, allowed clip r ∧ group G.original c.merge c.draw (rawAt G c r) = q) ∧
      Graph.count q ≤ c.cap ∧ classicalQ G.original q = v := by
  rw [kept,List.mem_toFinset,List.mem_filterMap]
  simp only [selected,point_result]
  constructor
  · rintro ⟨_, ⟨r,h,rfl⟩, hq⟩
    simp only [output] at hq
    split at hq
    · rename_i hc
      obtain ⟨rfl,rfl⟩ := Prod.mk.inj (Option.some.inj hq)
      exact ⟨⟨r,h,rfl⟩,hc,rfl⟩
    · contradiction
  · rintro ⟨⟨r,hr,rfl⟩,hc,rfl⟩
    exact ⟨_,⟨r,hr,rfl⟩,by simp [output,hc]⟩

def noHigher : Option ℚ → Option ℚ → Bool
  | none,_ => true
  | some _,none => false
  | some a,some b => decide (a ≤ b)

theorem noHigher_some (a b : ℚ) : noHigher (some a) (some b) = true ↔ a ≤ b := by
  simp [noHigher]

/-- Keep all tied optima. A graph of total weight zero has no defined score. -/
def optima (xs : Table (Row n)) : Finset (Part n × Option ℚ) :=
  (kept xs).filter fun z => z.2.isSome ∧ ∀ w ∈ kept xs, noHigher w.2 z.2 = true

theorem optima_iff (G : Weighted n) (c : Config n State) (clip : Bool)
    (q : Part n) (v : ℚ) :
    (q,some v) ∈ optima (resultTable G c clip) ↔
    (∃ r : ℝ, allowed clip r ∧ group G.original c.merge c.draw (rawAt G c r) = q) ∧
      Graph.count q ≤ c.cap ∧ classicalQ G.original q = some v ∧
    ∀ r : ℝ, allowed clip r →
      let p := group G.original c.merge c.draw (rawAt G c r)
      Graph.count p ≤ c.cap → noHigher (classicalQ G.original p) (some v) = true := by
  rw [optima,mem_filter,kept_iff]
  constructor
  · rintro ⟨⟨hr,hc,hv⟩,_,hm⟩
    refine ⟨hr,hc,hv,?_⟩
    intro r ok p bound
    exact hm (p,classicalQ G.original p) ((kept_iff G c clip _ _).mpr
      ⟨⟨r,ok,rfl⟩,bound,rfl⟩)
  · rintro ⟨hr,hc,hv,hm⟩
    refine ⟨⟨hr,hc,hv⟩,rfl,?_⟩
    rintro ⟨p,score⟩ hw
    obtain ⟨⟨r,ok,rfl⟩,bound,rfl⟩ := (kept_iff G c clip p score).mp hw
    exact hm r ok bound

#print axioms kept_iff
#print axioms optima_iff
end Louvain.SeuratResult

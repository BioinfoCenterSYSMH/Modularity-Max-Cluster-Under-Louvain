import MassGraph

namespace Louvain.MassRoots
open Finset

private def difference {b : ℕ} (i j : Fin (b + 1)) : Fin (2 * b + 1) :=
  ⟨i.val + b - j.val, by have := i.isLt; omega⟩

private theorem difference_cast {b : ℕ} (i j : Fin (b + 1)) :
    ((difference i j).val : ℚ) - b = (i.val : ℚ) - j.val := by
  have h : j.val ≤ i.val + b := by have := j.isLt; omega
  simp only [difference, Nat.cast_sub h, Nat.cast_add]
  ring

variable {n : ℕ} (G : Weighted n)

/-- All possible intersections are indexed by the differences of the two
integer coefficients. This is a proof-only set, never materialized by `collect`. -/
def breakpointSet : Finset ℚ :=
  let B := G.total
  (univ : Finset (Fin (2 * B + 1) × Fin (2 * (G.volume * G.volume) + 1))).image fun d =>
    G.factor * ((d.1.val : ℚ) - B) / ((d.2.val : ℚ) - (G.volume * G.volume : ℕ))

theorem roots_subset : Plan.roots G.form ⊆ breakpointSet G := by
  intro z hz
  obtain ⟨⟨a, b⟩, _, rfl⟩ := mem_image.mp hz
  apply mem_image.mpr
  refine ⟨(difference a.1 b.1, difference a.2 b.2), mem_univ _, ?_⟩
  change G.factor * (((difference a.1 b.1).val : ℚ) - G.total) /
    (((difference a.2 b.2).val : ℚ) - (G.volume * G.volume : ℕ)) = _
  rw [difference_cast, difference_cast]
  simp only [root, Weighted.form]
  ring

/-- Number of critical-point/right-limit pairs sufficient for adaptive scanning. -/
def attemptBudget : ℕ := (2 * G.total + 1) * (2 * (G.volume * G.volume) + 1) + 1

theorem roots_card_le : (Plan.roots G.form).card < attemptBudget G := by
  have h := card_le_card (roots_subset G)
  have hb : (breakpointSet G).card ≤ (2 * G.total + 1) * (2 * (G.volume * G.volume) + 1) := by
    apply card_image_le.trans_eq
    simp
  unfold attemptBudget
  omega

variable {α : Type}

/-- Count the actual boundary evaluations used by `Plan.collect`. -/
def boundaries (p : Plan G.Code α) : ℕ → ℚ → ℕ
  | 0, _ => 0
  | fuel + 1, x =>
    let s := (p.trace G.form x).2
    1 + if h : s.Nonempty then boundaries p fuel (s.min' h) else 0

theorem boundaries_le_roots (p : Plan G.Code α) (fuel : ℕ) (x : ℚ) :
    boundaries G p fuel x ≤ (Plan.above (Plan.roots G.form) x).card + 1 := by
  induction fuel generalizing x with
  | zero => simp [boundaries]
  | succ fuel ih =>
    unfold boundaries
    dsimp only
    split
    · rename_i h
      let t := (p.trace G.form x).2.min' h
      have hm : t ∈ (p.trace G.form x).2 := min'_mem _ h
      have hd := Plan.drop_count (Plan.trace_roots G.form p x hm) (Plan.trace_gt G.form p x t hm)
      have hb := ih t
      change 1 + boundaries G p fuel t ≤ _
      omega
    · omega

theorem boundaries_le (p : Plan G.Code α) (fuel : ℕ) (x : ℚ) :
    boundaries G p fuel x ≤ attemptBudget G := by
  have h := (boundaries_le_roots G p fuel x).trans
    (Nat.add_le_add_right (card_filter_le _ _) 1)
  exact h.trans (roots_card_le G)

def enumerate [DecidableEq α] (p : Plan G.Code α) : Finset α :=
  Plan.collect G.form p (attemptBudget G) 0

theorem collect_card_le [DecidableEq α] (p : Plan G.Code α) (fuel : ℕ) (x : ℚ) :
    (Plan.collect G.form p fuel x).card ≤ 2 * boundaries G p fuel x := by
  induction fuel generalizing x with
  | zero => simp [Plan.collect, boundaries]
  | succ fuel ih =>
    let a := p.run (fun m => pointQ G.form m x)
    let b := (p.trace G.form x).1
    let cuts := (p.trace G.form x).2
    let rest : Finset α := if h : cuts.Nonempty then Plan.collect G.form p fuel (cuts.min' h) else ∅
    change (insert a (insert b rest)).card ≤ _
    have cardAB : (insert a (insert b rest)).card ≤ rest.card + 2 := by
      have ha := card_insert_le a (insert b rest)
      have hb := card_insert_le b rest
      omega
    apply cardAB.trans
    change rest.card + 2 ≤ 2 * (1 + if h : cuts.Nonempty then
      boundaries G p fuel (cuts.min' h) else 0)
    by_cases h : cuts.Nonempty
    · have hd := ih (cuts.min' h)
      have hr : rest = Plan.collect G.form p fuel (cuts.min' h) := dif_pos h
      rw [hr, dif_pos h]
      omega
    · have hr : rest = ∅ := dif_neg h
      simp [hr, dif_neg h]

theorem enumerate_card_le [DecidableEq α] (p : Plan G.Code α) :
    (enumerate G p).card ≤ 2 * attemptBudget G :=
  (collect_card_le G p _ _).trans (Nat.mul_le_mul_left 2 (boundaries_le G p _ _))

/-- Soundness and completeness over all nonnegative real resolutions, using the
smaller difference-pair budget. State threaded through the deterministic plan
may include a pseudorandom generator state. -/
theorem enumerate_exact [DecidableEq α] (p : Plan G.Code α) (y : α) :
    y ∈ enumerate G p ↔ ∃ r : ℝ, 0 ≤ r ∧ p.run (fun m => point G.form m r) = y := by
  have h : (Plan.above (Plan.roots G.form) 0).card < attemptBudget G :=
    (card_filter_le _ _).trans_lt (roots_card_le G)
  simpa only [enumerate, Rat.cast_zero] using Plan.collect_exact G.form p (attemptBudget G) 0 h y

/-- Number of candidate entries inspected along a single chosen branch. -/
def menuEntries (choose : Menu G.Code → ℕ) : Plan G.Code α → ℕ
  | .done _ => 0
  | .ask m next => m.options.card + menuEntries choose (next (choose m))

@[simp] theorem menuEntries_bind {β : Type} (choose : Menu G.Code → ℕ)
    (p : Plan G.Code α) (k : α → Plan G.Code β) :
    menuEntries G choose (p.bind k) = menuEntries G choose p +
      menuEntries G choose (k (p.run choose)) := by
  induction p with
  | done _ => simp [Plan.bind, Plan.run, menuEntries]
  | ask m next ih => simp [Plan.bind, Plan.run, menuEntries, ih, Nat.add_assoc]

private theorem replay_entries (p : Plan G.Code α) (x : ℚ) (r : ℝ) (hx : (x : ℝ) < r)
    (h : ∀ z ∈ (p.trace G.form x).2, r < (z : ℝ)) :
    menuEntries G (fun m => point G.form m r) p =
      menuEntries G (fun m => right G.form m x) p := by
  induction p with
  | done _ => rfl
  | ask m next ih =>
    simp only [Plan.trace, menuEntries] at h ⊢
    rw [replay_menu G.form m x r hx (fun z hz => h z (mem_union_left _ hz))]
    rw [ih _ (fun z hz => h z (mem_union_right _ hz))]

theorem rightEntries_le (p : Plan G.Code α) (bound : ℕ)
    (runBound : ∀ r : ℝ, 0 ≤ r → menuEntries G (fun m => point G.form m r) p ≤ bound)
    (x : ℚ) (hx : 0 ≤ x) :
    menuEntries G (fun m => right G.form m x) p ≤ bound := by
  let cuts := (p.trace G.form x).2
  have hx' : (0 : ℝ) ≤ x := by exact_mod_cast hx
  by_cases h : cuts.Nonempty
  · let t := cuts.min' h
    have hxt : (x : ℝ) < (t : ℝ) := by
      exact_mod_cast Plan.trace_gt G.form p x t (min'_mem _ h)
    obtain ⟨r, hxr, hrt⟩ := exists_between hxt
    rw [← replay_entries G p x r hxr (fun z hz =>
      hrt.trans_le (by exact_mod_cast cuts.min'_le z hz))]
    exact runBound r (hx'.trans hxr.le)
  · let r : ℝ := x + 1
    have hxr : (x : ℝ) < r := by dsimp [r]; linarith
    rw [← replay_entries G p x r hxr (fun z hz => (h ⟨z, hz⟩).elim)]
    exact runBound r (hx'.trans hxr.le)

/-- Entries traversed by the exact evaluation and trace at each visited boundary. -/
def scanEntries (p : Plan G.Code α) : ℕ → ℚ → ℕ
  | 0, _ => 0
  | fuel + 1, x =>
    let s := (p.trace G.form x).2
    menuEntries G (fun m => pointQ G.form m x) p + menuEntries G (fun m => right G.form m x) p +
      if h : s.Nonempty then scanEntries p fuel (s.min' h) else 0

theorem scanEntries_le (p : Plan G.Code α) (bound : ℕ)
    (runBound : ∀ r : ℝ, 0 ≤ r → menuEntries G (fun m => point G.form m r) p ≤ bound)
    (fuel : ℕ) (x : ℚ) (hx : 0 ≤ x) :
    scanEntries G p fuel x ≤ (2 * bound) * boundaries G p fuel x := by
  induction fuel generalizing x with
  | zero => simp [scanEntries, boundaries]
  | succ fuel ih =>
    have hp := runBound (x : ℝ) (by exact_mod_cast hx)
    simp only [pointQ_eq] at hp
    have pair : menuEntries G (fun m => pointQ G.form m x) p +
        menuEntries G (fun m => right G.form m x) p ≤ 2 * bound := by
      have hq : menuEntries G (fun m => pointQ G.form m x) p ≤ bound := by
        simpa only [pointQ_eq] using hp
      have hr := rightEntries_le G p bound runBound x hx
      omega
    simp only [scanEntries, boundaries]
    split
    · rename_i h
      let next := (p.trace G.form x).2.min' h
      have hn := (Plan.trace_gt G.form p x next (min'_mem _ h)).le
      change _ + scanEntries G p fuel next ≤ (2 * bound) * (1 + boundaries G p fuel next)
      simpa only [Nat.mul_add, Nat.mul_one] using Nat.add_le_add pair (ih next (hx.trans hn))
    · simpa using pair

theorem enumeration_entries_le (p : Plan G.Code α) (bound : ℕ)
    (runBound : ∀ r : ℝ, 0 ≤ r → menuEntries G (fun m => point G.form m r) p ≤ bound) :
    scanEntries G p (attemptBudget G) 0 ≤ 2 * bound * attemptBudget G :=
  (scanEntries_le G p bound runBound _ _ (le_refl 0)).trans
    (Nat.mul_le_mul_left _ (boundaries_le G p _ _))

end Louvain.MassRoots

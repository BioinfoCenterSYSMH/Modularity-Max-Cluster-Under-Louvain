import SeuratFlow

namespace Louvain.SeuratOutput

open Finset

variable {n : ℕ}

def members (q : Part n) (g : Fin n) : Finset (Fin n) :=
  univ.filter fun v => q v = g

def size (q : Part n) (g : Fin n) : ℕ := (members q g).card

def strength (G : Graph n) (q : Part n) (u g : Fin n) : ℕ :=
  ∑ v ∈ members q g, G.weight u v

def meanLink (G : Graph n) (q : Part n) (u g : Fin n) : ℚ :=
  (strength G q u g : ℚ) / (size q g : ℚ)

/-- With canonical input labels, the index of a recipient is its first cell.
The recipient list and singleton list are fixed before the first transfer. -/
def recipients (q : Part n) : List (Fin n) :=
  (List.finRange n).filter fun g => q g = g ∧ 1 < size q g

def singles (q : Part n) : List (Fin n) :=
  (List.finRange n).filter fun u => size q (q u) = 1

/-- Ties retain the recipient order, including ties at zero connectivity. -/
def winners (G : Graph n) (q : Part n) (u : Fin n) (groups : List (Fin n)) : List (Fin n) :=
  groups.filter fun g => ∀ h ∈ groups, meanLink G q u h ≤ meanLink G q u g

/-- The supplied table gives a zero-based position for each tie size.
The default is used only on an empty list. -/
def pick (draw : ℕ → ℕ) (u : Fin n) (xs : List (Fin n)) : Fin n :=
  if h : 0 < xs.length then xs[draw xs.length % xs.length]'(Nat.mod_lt _ h) else u

def transfer (G : Graph n) (draw : ℕ → ℕ) (groups : List (Fin n))
    (q : Part n) (u : Fin n) : Part n :=
  Function.update q u (pick draw u (winners G q u groups))

/-- For disabled reassignment, the first singleton's original label represents
Seurat's common character label. It is disjoint from every recipient. -/
def commonSingleton (q : Part n) (xs : List (Fin n)) : Part n :=
  match xs with
  | [] => q
  | a :: rest => fun u => if u ∈ a :: rest then q a else q u

def regroup (G : Graph n) (merge : Bool) (draw : ℕ → ℕ) (q : Part n) : Part n :=
  if merge then
    if recipients q = [] then q
    else (singles q).foldl (transfer G draw (recipients q)) q
  else commonSingleton q (singles q)

/-- Canonical partitions after sequential singleton handling on the original
graph. Each transfer sees the labels and sizes after all preceding transfers. -/
def group (G : Graph n) (merge : Bool) (draw : ℕ → ℕ) (p : Part n) : Part n :=
  Graph.canon (regroup G merge draw (Graph.canon p))

theorem canon_congr {p q : Part n} (h : ∀ i j, p i = p j ↔ q i = q j) :
    Graph.canon p = Graph.canon q := by
  funext i
  unfold Graph.canon
  congr 1
  ext j
  simp [h]

theorem group_congr (G : Graph n) (merge : Bool) (draw : ℕ → ℕ) {p q : Part n}
    (h : ∀ i j, p i = p j ↔ q i = q j) :
    group G merge draw p = group G merge draw q := by
  unfold group
  rw [canon_congr h]

theorem group_canon (G : Graph n) (merge : Bool) (draw : ℕ → ℕ) (p : Part n) :
    group G merge draw (Graph.canon p) = group G merge draw p :=
  group_congr G merge draw (Graph.canon_same p)

theorem group_without_recipients (G : Graph n) (draw : ℕ → ℕ) (p : Part n)
    (h : recipients (Graph.canon p) = []) :
    group G true draw p = Graph.canon p := by
  simpa only [group, regroup, if_true, h] using canon_congr (Graph.canon_same p)

@[simp] theorem mem_recipients (q : Part n) (g : Fin n) :
    g ∈ recipients q ↔ q g = g ∧ 1 < size q g := by
  simp [recipients]

@[simp] theorem mem_singles (q : Part n) (u : Fin n) :
    u ∈ singles q ↔ size q (q u) = 1 := by
  simp [singles]

theorem pick_mem (draw : ℕ → ℕ) (u : Fin n) {xs : List (Fin n)} (hx : xs ≠ []) :
    pick draw u xs ∈ xs := by
  have h : 0 < xs.length := List.length_pos_iff.mpr hx
  unfold pick
  rw [dif_pos h]
  exact List.getElem_mem _

theorem winners_nonempty (G : Graph n) (q : Part n) (u : Fin n)
    {groups : List (Fin n)} (h : groups ≠ []) : winners G q u groups ≠ [] := by
  have hex : groups.toFinset.Nonempty := by
    cases groups with
    | nil => contradiction
    | cons a tail => exact ⟨a, by simp⟩
  obtain ⟨g, hg, hmax⟩ := Finset.exists_max_image _ (meanLink G q u) hex
  have hwin : g ∈ winners G q u groups := by
    simp only [winners, List.mem_filter, decide_eq_true_eq]
    exact ⟨List.mem_toFinset.mp hg, fun j hj => hmax j (List.mem_toFinset.mpr hj)⟩
  intro empty
  simp [empty] at hwin

/-- An actual transfer always picks a recipient attaining the maximum mean. -/
theorem transfer_max (G : Graph n) (draw : ℕ → ℕ) {groups : List (Fin n)}
    (h : groups ≠ []) (q : Part n) (u : Fin n) :
    let g := transfer G draw groups q u u
    g ∈ groups ∧ ∀ j ∈ groups, meanLink G q u j ≤ meanLink G q u g := by
  have hg := pick_mem draw u (winners_nonempty G q u h)
  simpa only [transfer, Function.update_self, winners, List.mem_filter, decide_eq_true_eq] using hg

theorem transfer_others (G : Graph n) (draw : ℕ → ℕ) (groups : List (Fin n))
    (q : Part n) {u v : Fin n} (h : v ≠ u) : transfer G draw groups q u v = q v := by
  simp [transfer, Function.update_of_ne h]

theorem unchanged (G : Graph n) (draw : ℕ → ℕ) (groups xs : List (Fin n))
    (q : Part n) (v : Fin n) (h : v ∉ xs) :
    xs.foldl (transfer G draw groups) q v = q v := by
  induction xs generalizing q with
  | nil => rfl
  | cons u tail ih =>
    rw [List.mem_cons, not_or] at h
    rw [List.foldl_cons, ih _ h.2, transfer_others G draw groups _ h.1]

theorem moved_to_recipient (G : Graph n) (draw : ℕ → ℕ) {groups : List (Fin n)}
    (h : groups ≠ []) (xs : List (Fin n)) (q : Part n) (v : Fin n) (hv : v ∈ xs) :
    xs.foldl (transfer G draw groups) q v ∈ groups := by
  induction xs generalizing q with
  | nil => simp at hv
  | cons u tail ih =>
    rw [List.foldl_cons]
    by_cases ht : v ∈ tail
    · exact ih _ ht
    rw [unchanged _ _ _ _ _ _ ht]
    have heq := (List.mem_cons.mp hv).resolve_right ht
    subst v
    exact (transfer_max G draw h q u).1


theorem recipient_not_single {q : Part n} {g : Fin n} (h : g ∈ recipients q) :
    g ∉ singles q := by
  obtain ⟨hfix, hsize⟩ := (mem_recipients _ _).mp h
  rw [mem_singles, hfix]
  exact ne_of_gt hsize

theorem positive_size (q : Part n) (u : Fin n) : 0 < size q (q u) :=
  card_pos.mpr ⟨u, by simp [members]⟩

/-- Every original recipient retains its representative, so the denominator
of its current mean is strictly positive at every prefix of the transfers. -/
theorem prefix_positive (G : Graph n) (draw : ℕ → ℕ) (q : Part n) (xs : List (Fin n))
    (hx : ∀ v ∈ xs, v ∈ singles q) {g : Fin n} (hg : g ∈ recipients q) :
    0 < size (xs.foldl (transfer G draw (recipients q)) q) g := by
  have hn : g ∉ xs := fun h => recipient_not_single hg (hx g h)
  have he : xs.foldl (transfer G draw (recipients q)) q g = g :=
    (unchanged G draw _ xs q g hn).trans ((mem_recipients _ _).mp hg).1
  exact card_pos.mpr ⟨g, by simp [members, he]⟩

/-- This integer comparison is the one used in the optimizer's output routine. -/
theorem prefix_transfer_max (G : Graph n) (draw : ℕ → ℕ) (q : Part n) (xs : List (Fin n))
    (hx : ∀ v ∈ xs, v ∈ singles q) (h : recipients q ≠ []) (u : Fin n) :
    let state := xs.foldl (transfer G draw (recipients q)) q
    let g := transfer G draw (recipients q) state u u
    g ∈ recipients q ∧ ∀ j ∈ recipients q,
      strength G state u j * size state g ≤ strength G state u g * size state j := by
  let state := xs.foldl (transfer G draw (recipients q)) q
  let g := transfer G draw (recipients q) state u u
  obtain ⟨hg, hmax⟩ := transfer_max G draw h state u
  refine ⟨hg, fun j hj => ?_⟩
  have pg : (0 : ℚ) < size state g := by exact_mod_cast prefix_positive G draw q xs hx hg
  have pj : (0 : ℚ) < size state j := by exact_mod_cast prefix_positive G draw q xs hx hj
  have hc := (div_le_div_iff₀ pj pg).mp (hmax j hj)
  exact_mod_cast hc

theorem canon_preserves_count (p : Part n) : Graph.count (Graph.canon p) = Graph.count p := by
  apply Nat.le_antisymm
  · exact SeuratExact.count_le_of_respects fun i j h => (Graph.canon_same p i j).mpr h
  · exact SeuratExact.count_le_of_respects fun i j h => (Graph.canon_same p i j).mp h

theorem singleton_has_own_id {q : Part n} (fixed : ∀ v, q (q v) = q v)
    {u : Fin n} (hu : u ∈ singles q) : q u = u := by
  have he : (members q (q u)).card = 1 := (mem_singles _ _).mp hu
  obtain ⟨a, ha⟩ := Finset.card_eq_one.mp he
  have hx : u ∈ members q (q u) := by simp [members]
  have hy : q u ∈ members q (q u) := by simp [members, fixed]
  rw [ha, Finset.mem_singleton] at hx hy
  exact hy.trans hx.symm

theorem other_is_recipient {q : Part n} (fixed : ∀ v, q (q v) = q v)
    {u : Fin n} (hu : u ∉ singles q) : q u ∈ recipients q := by
  rw [mem_singles] at hu
  have hpos := positive_size q u
  exact (mem_recipients q (q u)).mpr ⟨fixed u, by omega⟩


theorem canonical_fixed (p : Part n) (u : Fin n) :
    Graph.canon p (Graph.canon p u) = Graph.canon p u := by
  apply (Graph.canon_same p _ _).mpr
  have hm : Graph.canon p u ∈ univ.filter (fun v => p v = p u) := min'_mem _ _
  exact (mem_filter.mp hm).2

theorem count_split {q : Part n} (fixed : ∀ v, q (q v) = q v) :
    Graph.count q = (recipients q).toFinset.card + (singles q).toFinset.card := by
  have split : univ.image q = (recipients q).toFinset ∪ (singles q).toFinset := by
    ext g
    rw [mem_union, List.mem_toFinset, List.mem_toFinset, mem_image]
    constructor
    · rintro ⟨u, _, rfl⟩
      by_cases hu : u ∈ singles q
      · exact Or.inr ((singleton_has_own_id fixed hu).symm ▸ hu)
      · exact Or.inl (other_is_recipient fixed hu)
    · rintro (hg | hg)
      · exact ⟨g, mem_univ _, ((mem_recipients _ _).mp hg).1⟩
      · exact ⟨g, mem_univ _, singleton_has_own_id fixed hg⟩
  have dis : Disjoint (recipients q).toFinset (singles q).toFinset := by
    rw [Finset.disjoint_left]
    exact fun _ hg hs => recipient_not_single (List.mem_toFinset.mp hg) (List.mem_toFinset.mp hs)
  rw [Graph.count, split, card_union_of_disjoint dis]

theorem regroup_labels (G : Graph n) (draw : ℕ → ℕ) {q : Part n}
    (fixed : ∀ v, q (q v) = q v) (h : recipients q ≠ []) :
    univ.image (regroup G true draw q) = (recipients q).toFinset := by
  simp only [regroup, if_true, if_neg h]
  ext g
  rw [mem_image, List.mem_toFinset]
  constructor
  · rintro ⟨u, _, rfl⟩
    by_cases hu : u ∈ singles q
    · exact moved_to_recipient G draw h _ q u hu
    rw [unchanged _ _ _ _ _ _ hu]
    exact other_is_recipient fixed hu
  · intro hg
    exact ⟨g, mem_univ _, (unchanged _ _ _ _ _ _ (recipient_not_single hg)).trans
      ((mem_recipients _ _).mp hg).1⟩

theorem common_labels {q : Part n} (fixed : ∀ v, q (q v) = q v)
    {a : Fin n} {tail : List (Fin n)} (he : singles q = a :: tail) :
    univ.image (commonSingleton q (singles q)) = insert a (recipients q).toFinset := by
  have ha : a ∈ singles q := by simp [he]
  have hs := singleton_has_own_id fixed ha
  ext g
  rw [mem_image, mem_insert, List.mem_toFinset]
  constructor
  · rintro ⟨u, _, rfl⟩
    rw [he, commonSingleton, hs]
    by_cases hu : u ∈ singles q
    · exact Or.inl (if_pos (he ▸ hu))
    simp only [if_neg (show u ∉ a :: tail by rwa [← he])]
    exact Or.inr (other_is_recipient fixed hu)
  · rintro (rfl | hg)
    · exact ⟨g, mem_univ _, by simp [he, commonSingleton, hs]⟩
    · have hn : g ∉ a :: tail := by rw [← he]; exact recipient_not_single hg
      exact ⟨g, mem_univ _, by
        simp only [he, commonSingleton, if_neg hn]
        exact ((mem_recipients _ _).mp hg).1⟩


def singletonCount (p : Part n) : ℕ := (singles (Graph.canon p)).toFinset.card

/-- Count after postprocessing, in the notation of Seurat's cap test. -/
def finalCount (cells groups singles : ℕ) (merge : Bool) : ℕ :=
  if merge then
    if groups = singles then cells else groups - singles
  else groups - singles + (if singles = 0 then 0 else 1)

theorem no_recipients_all_single {q : Part n} (fixed : ∀ v, q (q v) = q v)
    (h : recipients q = []) : q = id := by
  funext u
  apply singleton_has_own_id fixed
  by_contra hn
  have found := other_is_recipient fixed hn
  simp [h] at found

theorem regroup_count (G : Graph n) (merge : Bool) (draw : ℕ → ℕ) (q : Part n)
    (fixed : ∀ v, q (q v) = q v) :
    Graph.count (regroup G merge draw q) =
    finalCount n (Graph.count q) (singles q).toFinset.card merge := by
  have hsplit := count_split fixed
  cases merge with
  | true =>
    by_cases h : recipients q = []
    · have hs : Graph.count q = (singles q).toFinset.card := by simpa [h] using hsplit
      have hc : Graph.count q = n := by rw [no_recipients_all_single fixed h]; simp [Graph.count]
      simp only [regroup, if_true, h, finalCount, if_pos hs]
      exact hc
    · have hp : 0 < (recipients q).toFinset.card := by
        rw [card_pos]
        simpa using h
      have hn : Graph.count q ≠ (singles q).toFinset.card := by omega
      simp only [finalCount, if_true, if_neg hn]
      unfold Graph.count at *
      rw [regroup_labels G draw fixed h]
      omega
  | false =>
    cases he : singles q with
    | nil => simp [finalCount, regroup, he, commonSingleton]
    | cons a tail =>
      have ha : a ∈ singles q := by simp [he]
      have hn : a ∉ (recipients q).toFinset :=
        fun h => recipient_not_single (List.mem_toFinset.mp h) ha
      have hp : 0 < (a :: tail).toFinset.card := card_pos.mpr ⟨a, by simp⟩
      rw [he] at hsplit
      simp only [finalCount, Bool.false_eq_true, if_false, if_neg (ne_of_gt hp), regroup]
      unfold Graph.count at *
      rw [common_labels fixed he, card_insert_of_not_mem hn]
      omega

/-- The final count depends on the raw counts alone. Changing the tie draw
may change the receiving labels while preserving this cap decision. -/
theorem group_count (G : Graph n) (merge : Bool) (draw : ℕ → ℕ) (p : Part n) :
    Graph.count (group G merge draw p) =
      finalCount n (Graph.count p) (singletonCount p) merge := by
  rw [group, canon_preserves_count, regroup_count G merge draw _ (canonical_fixed p),
      canon_preserves_count, singletonCount]


theorem canon_members (p : Part n) (u : Fin n) :
    members (Graph.canon p) (Graph.canon p u) = members p (p u) := by
  ext v
  simp [members, Graph.canon_same]

theorem singletonCount_raw (p : Part n) : singletonCount p = (singles p).length := by
  have he : singles (Graph.canon p) = singles p := by
    simp only [singles, size, canon_members]
  have hu : (singles p).Nodup := (List.nodup_finRange n).filter _
  rw [singletonCount, he, List.toFinset_card_of_nodup hu]

/-- The recipient order is the order of first occurrences in the original
cell vector, regardless of the raw optimizer's numeric group labels. -/
theorem recipient_first (p : Part n) (g : Fin n) :
    g ∈ recipients (Graph.canon p) ↔
      (∀ u, p u = p g → g ≤ u) ∧ 1 < size p (p g) := by
  rw [mem_recipients]
  have hi : Graph.canon p g ∈ members p (p g) := min'_mem _ _
  have hmin : ∀ u, p u = p g → Graph.canon p g ≤ u :=
    fun u hu => Finset.min'_le _ _ (mem_filter.mpr ⟨mem_univ u, hu⟩)
  constructor
  · rintro ⟨he, hsize⟩
    have hs := canon_members p g
    rw [he] at hs hmin
    exact ⟨hmin, by unfold size at *; rwa [hs] at hsize⟩
  · rintro ⟨hm, hs⟩
    have he : Graph.canon p g = g :=
      le_antisymm (hmin g rfl) (hm _ (mem_filter.mp hi).2)
    have hx := canon_members p g
    rw [he] at hx
    exact ⟨he, by unfold size at *; rwa [hx]⟩


end Louvain.SeuratOutput

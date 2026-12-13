module

public import KVReads.Halfspace.Tree.Halves
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset

/-!
# Building the signature partition

Enumerate the distinct labels of the original row IDs. For each label,
filter its class and split only if necessary. The list of labels is
bounded independently of the number of rows. In particular the
right-folding `List.dedup` compares against at most this many labels.
-/

@[expose] public section

namespace KVReads.Halfspace.Grouping

variable {n k : ℕ} {L : Type}

abbrev Entry (n : ℕ) (L : Type) := L × Finset (Fin n)

def tags (xs : List (Entry n L)) (c : Fin xs.length) : L := (xs.get c).1

def groups (xs : List (Entry n L)) (c : Fin xs.length) : Finset (Fin n) := (xs.get c).2

variable [DecidableEq L] {rows : Finset (Fin n)} {label : Fin n → L}
  {a : L} {x : Entry n L}

def labels (rows : Finset (Fin n)) (label : Fin n → L) : List L :=
  ((rows.sort (· ≤ ·)).map label).dedup

theorem mem_labels :
    a ∈ labels rows label ↔ ∃ i ∈ rows, label i = a := by
  simp [labels]

theorem labels_length (rows : Finset (Fin n)) (label : Fin n → L) :
    (labels rows label).length = (rows.image label).card := by
  have eq : (labels rows label).toFinset = rows.image label := by
    ext a
    rw [List.mem_toFinset, mem_labels, Finset.mem_image]
  rw [← eq, labels, List.toFinset_card_of_nodup (List.nodup_dedup _)]

def entries (rows : Finset (Fin n)) (label : Fin n → L) (a : L) :
    List (Entry n L) :=
  (pieces rows.card (rows.filter fun i => label i = a)).map fun s => (a, s)

theorem mem_entries :
    x ∈ entries rows label a ↔
      x.1 = a ∧ x.2 ∈ pieces rows.card (rows.filter fun i => label i = a) := by
  cases x
  simp [entries, eq_comm, and_comm]

theorem entries_subset (hx : x ∈ entries rows label a) :
    x.2 ⊆ rows.filter fun i => label i = a :=
  piece_subset (mem_entries.mp hx).2

def partition (rows : Finset (Fin n)) (label : Fin n → L) : List (Entry n L) :=
  (labels rows label).flatMap (entries rows label)

theorem partition_length (rows : Finset (Fin n)) (label : Fin n → L) :
    (partition rows label).length ≤ 2 * (rows.image label).card := by
  rw [← labels_length, partition]
  induction labels rows label with
  | nil => simp
  | cons a rest ih =>
    rw [List.flatMap_cons, List.length_append, List.length_cons, Nat.mul_add, Nat.mul_one]
    have : (entries rows label a).length ≤ 2 := by
      rw [entries, List.length_map]
      exact pieces_length ..
    omega

theorem partition_disjoint (rows : Finset (Fin n)) (label : Fin n → L) :
    (partition rows label).Pairwise (fun x y => Disjoint x.2 y.2) := by
  apply List.pairwise_flatMap.mpr
  constructor
  · intro a _
    rw [entries, List.pairwise_map]
    exact pieces_disjoint ..
  · have distinct : (labels rows label).Nodup := List.nodup_dedup _
    refine (List.nodup_iff_pairwise_ne.mp distinct).imp ?_
    intro a b ne x hx y hy
    apply Finset.disjoint_left.mpr
    intro i hi hj
    exact ne ((Finset.mem_filter.mp (entries_subset hx hi)).2.symm.trans
      (Finset.mem_filter.mp (entries_subset hy hj)).2)

theorem separate_groups (rows : Finset (Fin n)) (label : Fin n → L) :
    Pairwise (Function.onFun Disjoint (groups (partition rows label))) := by
  intro i j ne
  have hs := List.pairwise_iff_get.mp (partition_disjoint rows label)
  rcases lt_or_gt_of_ne ne with lt | gt
  · exact hs i j lt
  · exact (hs j i gt).symm

theorem uniform_rows (c : Fin (partition rows label).length) (i : Fin n)
    (hi : i ∈ groups (partition rows label) c) :
    i ∈ rows ∧ tags (partition rows label) c = label i := by
  obtain ⟨a, _, hx⟩ := List.mem_flatMap.mp
    (show (partition rows label).get c ∈ partition rows label from List.get_mem ..)
  obtain ⟨mem, eq⟩ := Finset.mem_filter.mp (entries_subset hx hi)
  exact ⟨mem, (mem_entries.mp hx).1.trans eq.symm⟩

theorem cover (rows : Finset (Fin n)) (label : Fin n → L) :
    Finset.univ.biUnion (groups (partition rows label)) = rows := by
  ext i
  constructor
  · intro hi
    obtain ⟨c, _, mem⟩ := Finset.mem_biUnion.mp hi
    exact (uniform_rows c i mem).1
  · intro hi
    have own : i ∈ rows.filter (fun j => label j = label i) :=
      Finset.mem_filter.mpr ⟨hi, rfl⟩
    obtain ⟨s, hs, mem⟩ := (pieces_cover (m := rows.card)).mpr own
    have inList : (label i, s) ∈ partition rows label :=
      List.mem_flatMap.mpr ⟨label i, mem_labels.mpr ⟨i, hi, rfl⟩,
        mem_entries.mpr ⟨rfl, hs⟩⟩
    obtain ⟨c, eq⟩ := List.mem_iff_get.mp inList
    refine Finset.mem_biUnion.mpr ⟨c, Finset.mem_univ _, ?_⟩
    rw [groups, eq]
    exact mem

theorem group_size (c : Fin (partition rows label).length) :
    (groups (partition rows label) c).Nonempty ∧
      2 * (groups (partition rows label) c).card ≤ rows.card + 1 := by
  obtain ⟨a, ha, hx⟩ := List.mem_flatMap.mp
    (show (partition rows label).get c ∈ partition rows label from List.get_mem ..)
  obtain ⟨i, hi, eq⟩ := mem_labels.mp ha
  exact piece_size (mem_entries.mp hx).2 ⟨i, Finset.mem_filter.mpr ⟨hi, eq⟩⟩
    (Finset.card_filter_le ..)

private theorem at_least_two (sizes : Fin k → ℕ) (m : ℕ) (large : 2 ≤ m)
    (total : ∑ c, sizes c = m) (half : ∀ c, 2 * sizes c ≤ m + 1) : 2 ≤ k := by
  by_contra! small
  have : 2 * m ≤ m + 1 := by
    calc
      _ = ∑ c, 2 * sizes c := by rw [← Finset.mul_sum, total]
      _ ≤ ∑ _ : Fin k, (m + 1) := Finset.sum_le_sum fun c _ => half c
      _ = k * (m + 1) := by simp
      _ ≤ 1 * (m + 1) := Nat.mul_le_mul_right _ (by omega)
      _ = _ := Nat.one_mul _
  omega

/-- The only global inputs to grouping are the node size and the proven
label-count bound. Coverage, disjointness and all child sizes are derived. -/
theorem split (large : 2 ≤ rows.card) (count : 2 * (rows.image label).card ≤ fanout) :
    Split rows (groups (partition rows label)) := by
  have separate :
      (↑(Finset.univ : Finset (Fin (partition rows label).length)) : Set _).PairwiseDisjoint
        (groups (partition rows label)) :=
    fun _ _ _ _ ne => separate_groups rows label ne
  refine ⟨cover .., separate, fun c => (group_size c).1, ?_,
    (partition_length ..).trans count, fun c => (group_size c).2⟩
  apply at_least_two (fun c => (groups (partition rows label) c).card) _ large
  · rw [← Finset.card_biUnion separate, cover]
  · exact fun c => (group_size c).2

end KVReads.Halfspace.Grouping

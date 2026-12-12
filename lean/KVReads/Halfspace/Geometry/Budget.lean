module

public import KVReads.Halfspace.Geometry.Signs

/-!
# The mixed children contain at most half the rows

The argument counts *unordered* pairs of support vertices. The union bound
may count a separating row more than once. In contrast, the sum of child
sizes equals the size of their union, by disjointness of the row partition.
-/

@[expose] public section

namespace KVReads.Halfspace.Geometry

open Finset

variable {d : ℕ} {R : Type} {K : R → Key d} {rows : Finset R}
    {h : Header d} {S : Finset (Point d)} {Q : Key d} {T : ℤ}

/-- A row separates some pair in `P`. -/
def crossing (K : R → Key d) (rows : Finset R) (P : Finset (Point d)) : Finset R :=
  rows.filter fun i => ∃ u ∈ P, ∃ v ∈ P, form (K i) u * form (K i) v < 0

theorem crossing_two (u v : Point d) :
    crossing K rows {u, v} = separators K rows u v := by
  ext i
  simp [crossing, separators, mul_comm (form (K i) v) (form (K i) u),
    not_lt_of_ge (mul_self_nonneg (form (K i) u)),
    not_lt_of_ge (mul_self_nonneg (form (K i) v))]

theorem Supports.crossing_le (support : Supports h (query Q T) S)
    (ok : PairCheck K rows h) (P : Finset (Point d)) (hP : P ∈ S.powersetCard 2) :
    (crossing K rows P).card ≤ rows.card / (2 * pairCount d) := by
  obtain ⟨hsub, hsize⟩ := mem_powersetCard.mp hP
  obtain ⟨u, v, _, rfl⟩ := card_eq_two.mp hsize
  have hu := hsub (show u ∈ ({u, v} : Finset _) by simp)
  have hv := hsub (show v ∈ ({u, v} : Finset _) by simp)
  rw [crossing_two]
  exact ok _ (support.vertex hu) _ (support.vertex hv) (support.pair hu hv)

theorem crossing_subset [DecidableEq R] :
    crossing K rows S ⊆ (S.powersetCard 2).biUnion (crossing K rows) := by
  intro i hi
  obtain ⟨hi', u, hu, v, hv, hneg⟩ := mem_filter.mp hi
  have hne : u ≠ v := by
    rintro rfl
    exact (mul_self_nonneg _).not_gt hneg
  refine mem_biUnion.mpr ⟨{u, v}, mem_powersetCard.mpr ⟨?_, ?_⟩, ?_⟩
  · exact insert_subset hu (singleton_subset_iff.mpr hv)
  · simp [hne]
  · rw [crossing_two]
    exact mem_filter.mpr ⟨hi', hneg⟩

/-- The whole set of separating rows is small, independently of how
equal signatures were split into children. -/
theorem Supports.crossing_half [DecidableEq R] (support : Supports h (query Q T) S)
    (ok : PairCheck K rows h) : 2 * (crossing K rows S).card ≤ rows.card := by
  have hsize : (S.powersetCard 2).card ≤ pairCount d := by
    rw [card_powersetCard]
    exact Nat.choose_le_choose 2 support.size
  calc
    _ ≤ 2 * ∑ P ∈ S.powersetCard 2, (crossing K rows P).card :=
      Nat.mul_le_mul_left 2 ((card_le_card crossing_subset).trans card_biUnion_le)
    _ ≤ 2 * ∑ _ ∈ S.powersetCard 2, rows.card / (2 * pairCount d) :=
      Nat.mul_le_mul_left 2 (sum_le_sum (support.crossing_le ok))
    _ = 2 * ((S.powersetCard 2).card * (rows.card / (2 * pairCount d))) := by
      rw [sum_const, smul_eq_mul]
    _ ≤ 2 * (pairCount d * (rows.card / (2 * pairCount d))) :=
      Nat.mul_le_mul_left 2 (Nat.mul_le_mul_right _ hsize)
    _ ≤ rows.card := by rw [← mul_assoc]; exact Nat.mul_div_le _ _

/-- The invariant checks original keys only at construction. For the
local bound, subgroups need not exhaust the node. Exact aggregation
separately requires coverage. -/
structure CheckedGroups {C : Type} (K : R → Key d) (rows : Finset R)
    (groups : C → Finset R) (h : Header d) (labels : C → Label d) : Prop where
  passed : PairCheck K rows h
  uniform : ∀ c, ∀ i ∈ groups c, labels c = signature h (K i)
  subset : ∀ c, groups c ⊆ rows
  separate : Pairwise (Function.onFun Disjoint groups)

variable {C : Type} {groups : C → Finset R} {labels : C → Label d}

theorem Supports.mixed [DecidableEq R] [Fintype C] (support : Supports h (query Q T) S)
    (ok : CheckedGroups K rows groups h labels) :
    2 * (∑ c with classify S (labels c) = .recurse, (groups c).card) ≤ rows.card := by
  let mixed := univ.filter fun c => classify S (labels c) = .recurse
  have hdis : (mixed : Set C).PairwiseDisjoint groups :=
    fun _ _ _ _ hne => ok.separate hne
  have hsub : mixed.biUnion groups ⊆ crossing K rows S := by
    intro i hi
    obtain ⟨c, hc, hi⟩ := mem_biUnion.mp hi
    have hrecurse := (mem_filter.mp hc).2
    rw [ok.uniform c i hi] at hrecurse
    exact mem_filter.mpr ⟨ok.subset c hi, Supports.recurse hrecurse⟩
  rw [← card_biUnion hdis]
  exact (Nat.mul_le_mul_left 2 (card_le_card hsub)).trans (support.crossing_half ok.passed)

end KVReads.Halfspace.Geometry

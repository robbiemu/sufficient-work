module

public import KVReads.RefineKV.ReadBudget.CountFloor
public import KVReads.RefineKV.ReadBudget.SortCost
import Mathlib.Tactic

/-! Evaluate the floors for all opening counts from the three sorted lists. -/

@[expose] public section

open scoped BigOperators

namespace KVReads.RefineKV

/-- After sorting, each prefix sum is obtained by adding the next coefficient. -/
def floorScan {R : Type*} [Zero R] [Add R] [Sub R] [Mul R] [Div R] [OfNat R 2]
    (initial : Totals R) (gains margins distortions : List R) : List R :=
  let g := gains.scanl (· + ·) 0
  let m := margins.scanl (· + ·) 0
  let d := distortions.scanl (· + ·) 0
  (g.zip m).zipWith (fun (gain, margin) distortion =>
    (⟨initial.mass + gain, initial.margin - margin, initial.distortion - distortion⟩ :
      Totals R).bound) d

private theorem foldl_add_eq {R : Type*} [AddMonoid R] (xs : List R) (z : R) :
    xs.foldl (· + ·) z = z + xs.sum := by
  induction xs generalizing z with
  | nil => simp
  | cons x xs ih => simp [ih, add_assoc]

variable {Page : Type*} [Fintype Page] [DecidableEq Page]

private theorem ranked_prefix_at (w : Page → ℝ) {k : ℕ} (hk : k ≤ Fintype.card Page) :
    (((rankedPages Finset.univ w).map w).scanl (· + ·) 0)[k]? = some (topSum w k) := by
  have hLength : k ≤ ((rankedPages Finset.univ w).map w).length := by
    simpa only [List.length_map, rankedPages_length, Finset.card_univ] using hk
  rw [List.getElem?_scanl, ite_eq_left hLength, foldl_add_eq, zero_add, ← List.map_take]
  exact congrArg some (sum_map_pages w _ (rankedPages_nodup _ w).take)

/-- Sort each of the three coefficient lists once and return the floors for
all counts from zero through the number of pages. -/
noncomputable def PageTable.countFloors (a : PageTable Page) : List ℝ :=
  let sorted (w : Page → ℝ) := (rankedPages Finset.univ w).map w
  floorScan ⟨a.initialMass, ∑ p, a.margin p, ∑ p, a.distortion p⟩
    (sorted a.gain) (sorted a.margin) (sorted a.distortion)

omit [DecidableEq Page] in
theorem PageTable.countFloors_length (a : PageTable Page) :
    a.countFloors.length = Fintype.card Page + 1 := by
  simp [countFloors, floorScan, rankedPages_length]

theorem PageTable.countFloors_at (a : PageTable Page) {k : ℕ}
    (hk : k ≤ Fintype.card Page) : a.countFloors[k]? = some (a.countFloor k) := by
  unfold countFloors floorScan
  simp only [List.zip, List.getElem?_zipWith, ranked_prefix_at _ hk]
  rfl

/-- Start with the initial totals and one gain, margin and distortion per page.
Return all count floors and the number of comparisons in the three sorts. -/
def countFloorsFromCoefficients {R : Type*} [Zero R] [Add R] [Sub R] [Mul R] [Div R] [OfNat R 2]
    [LE R] [DecidableLE R] (initial : Totals R) (gains margins distortions : List R) :
    List R × ℕ :=
  let ordered (xs : List R) := countedMergeSort xs fun x y => decide (y ≤ x)
  let g := ordered gains
  let m := ordered margins
  let d := ordered distortions
  (floorScan initial g.1 m.1 d.1, g.2 + m.2 + d.2)

/-- Materialize the coefficient lists from the page table before the sorts. -/
noncomputable def PageTable.countFloorsWithComparisons (a : PageTable Page) : List ℝ × ℕ :=
  let pages := (Finset.univ : Finset Page).toList
  countFloorsFromCoefficients ⟨a.initialMass, ∑ p, a.margin p, ∑ p, a.distortion p⟩
    (pages.map a.gain) (pages.map a.margin) (pages.map a.distortion)

omit [DecidableEq Page] in
theorem PageTable.countFloorsWithComparisons_eq (a : PageTable Page) :
    a.countFloorsWithComparisons.1 = a.countFloors := by
  have sorted (w : Page → ℝ) :
      (Finset.univ.toList.map w).mergeSort (fun x y => decide (y ≤ x)) =
        (rankedPages Finset.univ w).map w :=
    (List.map_mergeSort (l := Finset.univ.toList) (f := w)
      (r := fun p q => decide (w q ≤ w p)) (s := fun x y => decide (y ≤ x))
      (fun _ _ _ _ => rfl)).symm
  simp only [countFloorsWithComparisons, countFloorsFromCoefficients, countFloors,
    countedMergeSort_fst, sorted]

omit [DecidableEq Page] in
theorem PageTable.countFloors_comparisons_le (a : PageTable Page) (depth : ℕ)
    (hDepth : Fintype.card Page ≤ 2 ^ depth) :
    a.countFloorsWithComparisons.2 ≤ 3 * (Fintype.card Page * depth) := by
  have hOne (w : Page → ℝ) :
      (countedMergeSort (Finset.univ.toList.map w) (fun x y => decide (y ≤ x))).2 ≤
        Fintype.card Page * depth := by
    simpa only [List.length_map, Finset.length_toList, Finset.card_univ] using
      countedMergeSort_comparisons_le (Finset.univ.toList.map w)
        (fun x y => decide (y ≤ x)) depth (by simpa using hDepth)
  have hg := hOne a.gain
  have hm := hOne a.margin
  have hd := hOne a.distortion
  simp only [countFloorsWithComparisons, countFloorsFromCoefficients]
  omega

end KVReads.RefineKV

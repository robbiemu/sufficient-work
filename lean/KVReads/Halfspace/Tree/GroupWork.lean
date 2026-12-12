module

public import KVReads.Halfspace.Tree.Grouping
public import KVReads.Halfspace.Tree.Construction
import Mathlib.Tactic.Ring

/-!
# The cost of partitioning a node

Charge a merge-sort pass for each level of the split recursion, including
the singleton level. Charge the full distinct suffix on each step of the
right fold in `List.dedup`, even if equality stops it early. The filter
for each distinct label can classify every key again. Splitting a class
can sort it twice, once for each half.
-/

@[expose] public section

namespace KVReads.Halfspace.Grouping

variable {n m B : ℕ} {L : Type}

/-- A pass pays for splitting, merging and copying one ID. -/
def sortVisits (m : ℕ) : ℕ :=
  if m ≤ 1 then m
  else m + sortVisits (m/2) + sortVisits (m-m/2)
termination_by m
decreasing_by all_goals omega

theorem sortVisits_le (hm : m ≤ 2^B) : sortVisits m ≤ m * (B+1) := by
  induction B generalizing m with
  | zero =>
    rw [sortVisits, ite_eq_left (by simpa using hm), Nat.mul_one]
  | succ B ih =>
    rw [sortVisits]
    split
    · exact Nat.le_mul_of_pos_right _ (Nat.succ_pos _)
    · rw [pow_succ] at hm
      have left := ih (m := m/2) (by omega)
      have right := ih (m := m-m/2) (by omega)
      calc
        _ ≤ m + m/2 * (B+1) + (m-m/2) * (B+1) :=
          Nat.add_le_add (Nat.add_le_add le_rfl left) right
        _ = _ := by
          rw [Nat.add_assoc, ← Nat.add_mul, Nat.add_sub_of_le (by omega), Nat.mul_succ m (B+1),
            Nat.add_comm]

variable [DecidableEq L] {rows : Finset (Fin n)} {label : Fin n → L}

/-- All comparisons against the retained suffix are prepaid. -/
def comparisons : List L → ℕ
  | [] => 0
  | _ :: rest => rest.dedup.length + comparisons rest

theorem comparisons_le (xs : List L) :
    comparisons xs ≤ xs.dedup.length * xs.length := by
  induction xs with
  | nil => simp [comparisons]
  | cons a xs ih =>
    have mono : xs.dedup.length ≤ (a :: xs).dedup.length := by
      rw [List.dedup_cons]
      split <;> simp
    rw [comparisons, List.length_cons, Nat.mul_succ, Nat.add_comm]
    exact Nat.add_le_add (ih.trans (Nat.mul_le_mul_right _ mono)) mono

def signatureSteps (rows : Finset (Fin n)) (label : Fin n → L) : ℕ :=
  let xs := (rows.sort (· ≤ ·)).map label
  xs.length + comparisons xs + (labels rows label).length * rows.card

theorem signatureSteps_le (count : 2 * (rows.image label).card ≤ fanout) :
    signatureSteps rows label ≤ (fanout+1) * rows.card := by
  let xs := (rows.sort (· ≤ ·)).map label
  have h : comparisons xs ≤ (rows.image label).card * rows.card := by
    have length : xs.dedup.length = (rows.image label).card := labels_length rows label
    exact (comparisons_le xs).trans_eq (by rw [length]; simp [xs])
  simp only [signatureSteps, List.length_map, Finset.length_sort, labels_length]
  calc
    _ ≤ rows.card + (rows.image label).card * rows.card +
        (rows.image label).card * rows.card :=
      Nat.add_le_add (Nat.add_le_add le_rfl h) le_rfl
    _ = (2 * (rows.image label).card + 1) * rows.card := by ring
    _ ≤ _ := Nat.mul_le_mul_right _ (Nat.add_le_add_right count _)

/-- Prepay sorting both sides even if the class will stay intact. -/
def classSorts (rows : Finset (Fin n)) (label : Fin n → L) : ℕ :=
  ((labels rows label).map fun a =>
    2 * sortVisits (rows.filter fun i => label i = a).card).sum

theorem classSorts_le (hm : rows.card ≤ 2^B) :
    classSorts rows label ≤ 2 * (labels rows label).length * (rows.card * (B+1)) := by
  unfold classSorts
  induction labels rows label with
  | nil => simp
  | cons a rest ih =>
    have sub := Finset.card_filter_le rows (fun i => label i = a)
    have left := Nat.mul_le_mul_left 2 ((sortVisits_le (sub.trans hm)).trans
      (Nat.mul_le_mul_right (B+1) sub))
    rw [List.map_cons, List.sum_cons, List.length_cons, Nat.mul_succ, Nat.add_mul, Nat.add_comm]
    exact Nat.add_le_add ih left

/-- Besides sorting, charge four complete row passes per class for
filtering, sizing, splitting and copying. For each child, allow four
row passes. Eight traversals of the entry list cover resolving its
group during preparation and again when packing its label, descendant,
aggregate and row count. -/
def groupVisits (rows : Finset (Fin n)) (label : Fin n → L) (k : ℕ) : ℕ :=
  classSorts rows label + 4 * (labels rows label).length * rows.card +
    4 * k * rows.card + 8 * k * k

private theorem group_arithmetic {classes k limit sorts : ℕ}
    (bound : sorts ≤ 2 * classes * (m * (B+1)))
    (hc : classes ≤ limit) (hk : k ≤ limit) (small : k ≤ m) :
    sorts + 4 * classes * m + 4 * k * m + 8 * k * k ≤
      18 * limit * (m * (B+1)) := by
  have large := Nat.le_mul_of_pos_right m (Nat.succ_pos B)
  calc
    _ ≤ 2 * limit * (m * (B+1)) + 4 * limit * (m * (B+1)) +
        4 * limit * (m * (B+1)) + 8 * limit * (m * (B+1)) :=
      Nat.add_le_add (Nat.add_le_add (Nat.add_le_add
        (bound.trans (Nat.mul_le_mul_right _ (Nat.mul_le_mul_left _ hc)))
        (Nat.mul_le_mul (Nat.mul_le_mul_left _ hc) large))
        (Nat.mul_le_mul (Nat.mul_le_mul_left _ hk) large))
        (Nat.mul_le_mul (Nat.mul_le_mul_left _ hk) (small.trans large))
    _ = _ := by ring

theorem groupVisits_le (hm : rows.card ≤ 2^B) (large : 2 ≤ rows.card)
    (count : 2 * (rows.image label).card ≤ fanout) :
    groupVisits rows label (partition rows label).length ≤ 18 * fanout * (rows.card * (B+1)) := by
  have ok := split large count
  exact group_arithmetic (classSorts_le hm) (by rw [labels_length]; omega)
    ok.bounded ok.child_count

end KVReads.Halfspace.Grouping

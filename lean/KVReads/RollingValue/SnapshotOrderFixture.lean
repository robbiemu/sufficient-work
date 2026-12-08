module

public import KVReads.RollingValue.Snapshot
import Mathlib.Tactic.NormNum

/-! Consecutive appends seal two equal source rows with different occurrence weights.
The two histories exercise an empty suffix and a nonempty protected suffix. -/

@[expose] public section

open KVReads.AttentionRefinement

namespace KVReads.RollingValue.SnapshotOrderFixture

def emptySuffix : Cache ℕ := Cache.empty.appendRows 1 0 [7, 7]
def protectedSuffix : Cache ℕ := Cache.empty.appendRows 1 1 [7, 7, 3]

def occurrenceWeight (cache : Cache ℕ) (p : cache.Page) (_ : cache.Row p) : ℕ :=
  match p with
  | some j => j.val + 1
  | none => 4

theorem empty_suffix_order :
    emptySuffix.sealed = [[7], [7]] ∧ emptySuffix.tail = [] ∧
      emptySuffix.flattenRows (occurrenceWeight emptySuffix) = [1, 2] := by decide

theorem protected_suffix_order :
    protectedSuffix.sealed = [[7], [7]] ∧ protectedSuffix.tail = [3] ∧
      protectedSuffix.flattenRows (occurrenceWeight protectedSuffix) = [1, 2, 4] := by decide

/-- Compare the paged real numerator with the flat weighted list in history order. -/
private theorem weighted_numerator (cache : Cache ℕ) :
    numerator (fun p i ↦ (occurrenceWeight cache p i : ℝ)) (cache.original (fun n ↦ (n : ℝ))) =
      (List.zipWith (fun w n : ℕ ↦ (w : ℝ) * n)
        (cache.flattenRows (occurrenceWeight cache)) cache.rows).sum := by
  rw [cache.numerator_eq_visible_sum, ← cache.flattenRows_map (occurrenceWeight cache) (fun n ↦ (n : ℝ))]
  simp [List.zipWith_map_left]

theorem empty_suffix_numerator :
    numerator (fun p i ↦ (occurrenceWeight emptySuffix p i : ℝ))
      (emptySuffix.original (fun n ↦ (n : ℝ))) = 21 := by
  rw [weighted_numerator, empty_suffix_order.2.2, show emptySuffix.rows = [7, 7] by decide]
  norm_num

theorem protected_suffix_numerator :
    numerator (fun p i ↦ (occurrenceWeight protectedSuffix p i : ℝ))
      (protectedSuffix.original (fun n ↦ (n : ℝ))) = 33 := by
  rw [weighted_numerator, protected_suffix_order.2.2, show protectedSuffix.rows = [7, 7, 3] by decide]
  norm_num

end KVReads.RollingValue.SnapshotOrderFixture

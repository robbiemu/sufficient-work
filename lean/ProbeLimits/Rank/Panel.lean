module

public import ProbeLimits.Rank.Order
public import ProbeLimits.Rank.Gradients
import Mathlib.Tactic.Linarith

/-! Place the base and reversed orders in the open intervals of the gradient chart.
The open intervals allow the same 64 projected rows and query on every marked panel. -/

@[expose] public section

noncomputable section

namespace ProbeLimits.Rank.Gradient

open Finset

def headLevel (i : Row) : ℝ := (64 - (i.val : ℝ)) / (4 * 65)

/-- Decreasing full scores on the 192 slots for the front, middle and back blocks. -/
def fullLevel (slot : ℕ) : ℝ := 1/4 + (192 - (slot : ℝ)) / (8 * 193)

def bank (slots : Row → ℕ) (i : Row) : Space := candidate (headLevel i) (fullLevel (slots i))

def fullKey (rows : Row → Space) (i : Row) : ℝ := -cosine query (rows i)

private theorem head_range (i : Row) : 0 < headLevel i ∧ headLevel i < 1/4 := by
  have hl : (i.val : ℝ) < 64 := by exact_mod_cast i.isLt
  unfold headLevel
  constructor <;> linarith [Nat.cast_nonneg (α := ℝ) i.val]

private theorem head_strict : StrictAnti headLevel := by
  intro i j h
  have hv : (i.val : ℝ) < (j.val : ℝ) := by exact_mod_cast h
  unfold headLevel
  linarith

private theorem full_strict : StrictAnti fullLevel := by
  intro i j h
  have hv : (i : ℝ) < j := by exact_mod_cast h
  unfold fullLevel
  linarith

private theorem full_range {slot : ℕ} (hs : slot < 192) : 1/4 < fullLevel slot ∧ fullLevel slot < 3/8 := by
  have hr : (slot : ℝ) < 192 := by exact_mod_cast hs
  unfold fullLevel
  constructor <;> linarith [Nat.cast_nonneg (α := ℝ) slot]

private theorem base_range (i : Row) : baseKey i < 192 := by unfold baseKey; omega

private theorem moved_range (marks : Finset Row) (i : Row) : movedKey marks i < 192 := by
  unfold movedKey baseKey
  repeat' split
  all_goals omega

theorem bank_scores (slots : Row → ℕ) (range : ∀ i, slots i < 192) (i : Row) :
    ‖bank slots i‖ = 1 ∧ cosine (head query) (head (bank slots i)) = headLevel i ∧
      cosine query (bank slots i) = fullLevel (slots i) :=
  realizes_keys (head_range i) (full_range (range i))

/-- Both projected and full orders of the base bank increase in the given proxy IDs
when expressed as ranks. Here projected cosine decreases and the negative full key increases. -/
theorem base_perfect :
    StrictAnti (fun i ↦ cosine (head query) (head (bank baseKey i))) ∧
      StrictMono (fullKey (bank baseKey)) := by
  constructor
  · intro i j h
    simpa only [(bank_scores _ base_range _).2.1] using head_strict h
  · intro i j h
    simp only [fullKey, (bank_scores _ base_range _).2.2, neg_lt_neg_iff]
    exact full_strict (baseKey_strict h)

/-- Every marked bank preserves the projected coordinates and all candidate lengths.
Unmarked IDs preserve the entire four-dimensional numerical reply. -/
theorem observations (marks : Finset Row) :
    (∀ i, head (bank (movedKey marks) i) = head (bank baseKey i)) ∧
    (∀ i, ‖bank (movedKey marks) i‖ = 1 ∧ ‖bank baseKey i‖ = 1) ∧
    (∀ i ∉ marks, bank baseKey i = bank (movedKey marks) i) := by
  refine ⟨fun _ ↦ head_fixed .., fun i ↦ ⟨(bank_scores _ (moved_range marks) i).1,
    (bank_scores _ base_range i).1⟩, ?_⟩
  intro i hi
  simp [bank, unmarked_key hi]

/-- The full Euclidean cosine graph has precisely the inversions counted in the census. -/
theorem marked_inversions (marks : Finset Row) :
    inversions (fullKey (bank (movedKey marks))) = inversions (movedKey marks) := by
  ext ⟨i, j⟩
  simp only [inversions, mem_filter, mem_univ, true_and, fullKey,
    (bank_scores _ (moved_range marks) _).2.2, neg_lt_neg_iff, full_strict.lt_iff_gt]

theorem marked_keys_injective (marks : Finset Row) : Function.Injective (fullKey (bank (movedKey marks))) := by
  intro i j h
  simp only [fullKey, (bank_scores _ (moved_range marks) _).2.2, neg_inj] at h
  exact movedKey_injective _ (full_strict.injective h)

end ProbeLimits.Rank.Gradient

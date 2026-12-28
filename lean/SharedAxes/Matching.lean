module

public import Mathlib.LinearAlgebra.Matrix.IsDiag
public import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Linarith

/-! Equality in the entrywise estimate forces the support to be a partial matching. -/

@[expose] public section

namespace SharedAxes

open Matrix
open scoped BigOperators

variable {m n : Type*}

/-- No two supported entries share a row or a column. -/
def PartialMatching (T : Matrix m n ℝ) : Prop :=
  (∀ i j k, T i j ≠ 0 → T i k ≠ 0 → j = k) ∧
  (∀ j i k, T i j ≠ 0 → T k j ≠ 0 → i = k)

theorem PartialMatching.transpose {T : Matrix m n ℝ} (hT : PartialMatching T) :
    PartialMatching Tᵀ := ⟨hT.2, hT.1⟩

variable [Fintype m] [Fintype n]

def entrySum (T : Matrix m n ℝ) : ℝ := ∑ i, ∑ j, |T i j|

def pairing (W T : Matrix m n ℝ) : ℝ := ∑ i, ∑ j, W i j * T i j

/-- The two Euclidean ball constraints used in the equality argument. -/
def RowColumnBounds (W : Matrix m n ℝ) : Prop :=
  (∀ i, ∑ j, (W i j)^2 ≤ 1) ∧ (∀ j, ∑ i, (W i j)^2 ≤ 1)

private theorem abs_le_one_of_sum_sq_le {ι : Type*} [Fintype ι] (v : ι → ℝ)
    (h : ∑ k, (v k)^2 ≤ 1) (j : ι) : |v j| ≤ 1 := by
  have hsq := (Finset.single_le_sum (f := fun k ↦ (v k)^2)
    (fun k _ ↦ sq_nonneg (v k)) (Finset.mem_univ j)).trans h
  rw [← sq_abs] at hsq
  exact le_of_sq_le_sq (by simpa using hsq) zero_le_one

private theorem entry_bound {w t : ℝ} (hw : |w| ≤ 1) : w * t ≤ |t| := by
  calc
    w * t ≤ |w * t| := le_abs_self _
    _ = |w| * |t| := abs_mul _ _
    _ ≤ |t| := by simpa using mul_le_mul_of_nonneg_right hw (abs_nonneg t)

theorem pairing_le_entrySum {W : Matrix m n ℝ} (hW : RowColumnBounds W)
    (T : Matrix m n ℝ) : pairing W T ≤ entrySum T :=
  Finset.sum_le_sum fun i _ ↦ Finset.sum_le_sum fun j _ ↦
    entry_bound (abs_le_one_of_sum_sq_le _ (hW.1 i) j)

private theorem unique_unit_entry {ι : Type*} [Fintype ι] (v : ι → ℝ)
    (h : ∑ k, (v k)^2 ≤ 1) {i j : ι} (hi : |v i| = 1) (hj : |v j| = 1) : i = j := by
  classical
  by_contra hij
  have hj' := Finset.single_le_sum (f := fun k ↦ (v k)^2) (fun k _ ↦ sq_nonneg (v k))
    (Finset.mem_erase.mpr ⟨Ne.symm hij, Finset.mem_univ j⟩)
  rw [← Finset.sum_erase_add _ _ (Finset.mem_univ i)] at h
  rw [← sq_abs, hj] at hj'
  rw [← sq_abs (v i), hi] at h
  linarith

/-- Equality forces every supported target entry to use an entire dual row and column. -/
theorem matching_of_pairing_eq {W T : Matrix m n ℝ} (hW : RowColumnBounds W)
    (h : pairing W T = entrySum T) : PartialMatching T := by
  have hle (i : m) (j : n) : W i j * T i j ≤ |T i j| :=
    entry_bound (abs_le_one_of_sum_sq_le _ (hW.1 i) j)
  have hrow := (Finset.sum_eq_sum_iff_of_le fun i _ ↦
    Finset.sum_le_sum fun j _ ↦ hle i j).mp h
  have hunit (i : m) (j : n) (ht : T i j ≠ 0) : |W i j| = 1 := by
    have he := (Finset.sum_eq_sum_iff_of_le fun k _ ↦ hle i k).mp
      (hrow i (Finset.mem_univ i)) j (Finset.mem_univ j)
    have ha := congrArg abs he
    rw [abs_mul, abs_abs] at ha
    exact (mul_right_cancel₀ (abs_ne_zero.mpr ht)) (ha.trans (one_mul _).symm)
  exact ⟨fun i j k hj hk ↦ unique_unit_entry _ (hW.1 i) (hunit i j hj) (hunit i k hk),
    fun j i k hi hk ↦ unique_unit_entry _ (hW.2 j) (hunit i j hi) (hunit k j hk)⟩

omit [Fintype m] in
theorem PartialMatching.gram_isDiag {T : Matrix m n ℝ} (hT : PartialMatching T) :
    (T * Tᵀ).IsDiag := by
  intro i k hik
  apply Finset.sum_eq_zero
  intro j _
  by_cases hi : T i j = 0
  · simp [hi]
  · have hk : T k j = 0 := by
      by_contra hk
      exact hik (hT.2 j i k hi hk)
    simp [hk]

end SharedAxes

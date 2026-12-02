module

public import Mathlib.LinearAlgebra.UnitaryGroup
public import Mathlib.Analysis.Real.Sqrt
import Mathlib.Order.Interval.Finset.Fin
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! An explicit orthogonal basis for the nested partitions obtained by splitting off
one coordinate at a time. The first column is constant. Each subsequent column is a
mean-zero contrast between the coordinate split off and the remaining suffix. -/

@[expose] public section

namespace GaugeFloors.NestedDeterministic

open scoped BigOperators
open Matrix Finset Real

variable {n : ℕ}

/-- The contrast is positive at the split, negative on the remaining block, and zero outside. -/
def contrast (r : Fin n) (i : Fin (n+1)) : ℝ :=
  if i = r.castSucc then (n-r.val : ℕ) else if r.castSucc < i then -1 else 0

theorem contrast_sum (r : Fin n) : ∑ i, contrast r i = 0 := by
  have h (i : Fin (n+1)) : contrast r i =
      (if i = r.castSucc then ((n-r.val : ℕ) : ℝ) else 0) -
      (if r.castSucc < i then 1 else 0) := by
    by_cases hi : i = r.castSucc
    · simp [hi, contrast]
    · simp [hi, contrast]
      split <;> norm_num
  simp_rw [h]
  rw [Finset.sum_sub_distrib]
  simp [Finset.sum_boole, Finset.filter_lt_eq_Ioi, Fin.card_Ioi]

private theorem contrast_cross {r s : Fin n} (hrs : r < s) :
    ∑ i, contrast r i * contrast s i = 0 := by
  have h (i : Fin (n+1)) : contrast r i * contrast s i = -contrast s i := by
    by_cases hi : i < s.castSucc
    · simp [contrast, hi.ne, not_lt_of_ge hi.le]
    · have hr : r.castSucc < i := lt_of_lt_of_le (by exact_mod_cast hrs) (le_of_not_gt hi)
      rw [show contrast r i = -1 by simp [contrast, hr.ne', hr], neg_one_mul]
  simp_rw [h]
  simp [contrast_sum]

/-- Columns before normalization. -/
def column (j : Fin (n+1)) : Fin (n+1) → ℝ := Fin.cases (fun _ ↦ 1) contrast j

theorem column_dot_zero {j k : Fin (n+1)} (hjk : j ≠ k) :
    ∑ i, column j i * column k i = 0 := by
  induction j using Fin.cases with
  | zero =>
    induction k using Fin.cases with
    | zero => exact (hjk rfl).elim
    | succ k => simpa [column] using contrast_sum k
  | succ j =>
    induction k using Fin.cases with
    | zero => simpa [column] using contrast_sum j
    | succ k =>
      have hne : j ≠ k := fun h ↦ hjk (congrArg Fin.succ h)
      rcases lt_or_gt_of_ne hne with h | h
      · simpa [column] using contrast_cross h
      · simpa [column, mul_comm] using contrast_cross h

noncomputable def length (j : Fin (n+1)) : ℝ := √(∑ i, column j i ^ 2)

theorem length_pos (j : Fin (n+1)) : 0 < length j := by
  apply Real.sqrt_pos.mpr
  apply Finset.sum_pos'
  · exact fun i _ ↦ sq_nonneg _
  · induction j using Fin.cases with
    | zero => exact ⟨0, mem_univ _, by simp [column]⟩
    | succ r =>
      refine ⟨r.castSucc, mem_univ _, ?_⟩
      have h : 0 < ((n-r.val : ℕ) : ℝ) := by exact_mod_cast Nat.sub_pos_of_lt r.isLt
      change 0 < (contrast r r.castSucc)^2
      rw [show contrast r r.castSucc = ((n-r.val : ℕ) : ℝ) by simp [contrast]]
      exact sq_pos_of_pos h

/-- The uniform-leading-vector orthogonal matrix for the nested partition. -/
noncomputable def basisMatrix (n : ℕ) : Matrix (Fin (n+1)) (Fin (n+1)) ℝ :=
  Matrix.of fun i j ↦ column j i / length j

theorem basis_columns (n : ℕ) : (basisMatrix n)ᵀ * basisMatrix n = 1 := by
  ext j k
  simp only [Matrix.mul_apply, Matrix.transpose_apply, basisMatrix, Matrix.of_apply, Matrix.one_apply]
  simp_rw [div_mul_div_comm, div_eq_mul_inv, ← Finset.sum_mul]
  rw [← div_eq_mul_inv]
  split_ifs with hjk
  · subst k
    simp_rw [← sq]
    rw [length, Real.sq_sqrt (sum_nonneg fun i _ ↦ sq_nonneg _)]
    exact div_self (Real.sqrt_pos.mp (length_pos j)).ne'
  · rw [column_dot_zero hjk, zero_div]

theorem basis_rows (n : ℕ) : basisMatrix n * (basisMatrix n)ᵀ = 1 :=
  (mem_orthogonalGroup_iff (Fin (n+1)) ℝ).mp
    ((mem_orthogonalGroup_iff' (Fin (n+1)) ℝ).mpr (basis_columns n))

theorem uniform_product (i j : Fin (n+1)) :
    basisMatrix n i 0 * basisMatrix n j 0 = 1 / (n+1 : ℝ) := by
  simp [basisMatrix, length, column, ← sq]
  exact Real.sq_sqrt (by positivity)

end GaugeFloors.NestedDeterministic

module

public import FixedGridQuantization.Determinant.RowMinima
public import FixedGridQuantization.Determinant.EraseMean
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Determinant contraction under uniform within-row minima. -/

@[expose] public section

open scoped BigOperators

namespace FixedGridQuantization

variable {n : Type*} [Fintype n] [DecidableEq n] [Nonempty n]

theorem row_minima_sum_le_one (P : Matrix n n ℝ) (hP : RowStochastic P)
    (v : n → ℝ) (hv : ∀ i j, v i ≤ P i j) : ∑ i, v i ≤ 1 := by
  let k : ℝ := Fintype.card n
  have hk : 0 < k := by dsimp [k]; exact_mod_cast Fintype.card_pos
  have hper (i : n) : v i ≤ 1 / k := by
    apply (le_div_iff₀ hk).2
    calc
      v i * k = ∑ _j : n, v i := by simp [k, mul_comm]
      _ ≤ ∑ j, P i j := Finset.sum_le_sum fun j _ ↦ hv i j
      _ = 1 := Matrix.sum_row_of_mem_rowStochastic hP i
  calc
    ∑ i, v i ≤ ∑ _ : n, 1 / k := Finset.sum_le_sum fun i _ ↦ hper i
    _ = 1 := by simp [k, show (Fintype.card n : ℝ) ≠ 0 from hk.ne']

theorem rowStochastic_det_le_minima (A : Matrix n n ℝ) (hA : RowStochastic A)
    (v : n → ℝ) (hv : ∀ i, 0 ≤ v i) (hmin : ∀ i j, v i ≤ A i j) :
    |A.det| ≤ (1 - ∑ i, v i) ^ (Fintype.card n - 1) := by
  classical
  let k : ℝ := Fintype.card n
  let d (i : n) : ℝ := 1 - k * v i
  have hk : 0 < k := by dsimp [k]; exact_mod_cast Fintype.card_pos
  have hsum (i : n) : (∑ j, (A i j - v i)) = d i := by
    rw [Finset.sum_sub_distrib, Matrix.sum_row_of_mem_rowStochastic hA i]
    simp [d, k]
  have hd (i : n) : 0 ≤ d i := by
    rw [← hsum]
    exact Finset.sum_nonneg fun j _ ↦ sub_nonneg.mpr (hmin i j)
  let P : Matrix n n ℝ := Matrix.of fun i j ↦ if 0 < d i then (A i j - v i) / d i else 1 / k
  have hP : RowStochastic P := by
    apply Matrix.mem_rowStochastic_iff_sum.mpr
    refine ⟨?_, ?_⟩
    · intro i j
      change 0 ≤ if 0 < d i then (A i j - v i) / d i else 1 / k
      split_ifs with h
      · exact div_nonneg (sub_nonneg.mpr (hmin i j)) (hd i)
      · positivity
    · intro i
      by_cases h : 0 < d i
      · change (∑ j, if 0 < d i then (A i j - v i) / d i else 1 / k) = 1
        simp only [h, ↓reduceIte, div_eq_mul_inv, ← Finset.sum_mul, hsum, mul_inv_cancel₀ h.ne']
      · change (∑ _j : n, if 0 < d i then _ else 1 / k) = 1
        simp [h, k, show (Fintype.card n : ℝ) ≠ 0 from hk.ne']
  have hmix : A = Matrix.of fun i j ↦ v i + d i * P i j := by
    ext i j
    change A i j = v i + d i * (if 0 < d i then (A i j - v i) / d i else 1 / k)
    split_ifs with h
    · field_simp [h.ne']
      ring
    · have hz : d i = 0 := le_antisymm (le_of_not_gt h) (hd i)
      have he : A i j = v i := by
        have := Finset.single_le_sum (f := fun l ↦ A i l - v i)
          (fun l _ ↦ sub_nonneg.mpr (hmin i l)) (Finset.mem_univ j)
        rw [hsum i, hz] at this
        exact le_antisymm (sub_nonpos.mp this) (hmin i j)
      rw [hz, zero_mul, add_zero, he]
  have hmean : (∑ i, d i) / k = 1 - ∑ i, v i := by
    change (∑ i, (1 - k * v i)) / k = _
    rw [Finset.sum_sub_distrib, ← Finset.mul_sum]
    simp only [Finset.sum_const, Finset.card_univ, nsmul_eq_mul, mul_one]
    field_simp [hk.ne']
    change k - k * (∑ i, v i) = k * (1 - ∑ i, v i)
    ring
  calc
    |A.det| = |(Matrix.of fun i j ↦ v i + d i * P i j).det| := congrArg (abs ∘ Matrix.det) hmix
    _ ≤ (∏ i, d i) + ∑ i, v i * ∏ j ∈ Finset.univ.erase i, d j :=
      abs_det_rowMixture_le P hP v d hv hd
    _ = eraseProducts d / k := rowMixture_bound_eq_mean_erase_products v
    _ ≤ ((∑ i, d i) / k) ^ (Fintype.card n - 1) := eraseProducts_mean_le d hd
    _ = _ := by rw [hmean]

end FixedGridQuantization

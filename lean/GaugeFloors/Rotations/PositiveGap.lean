module

public import GaugeFloors.Rotations.Alignment
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! The two-channel obstruction. The channel square-root matrix of the manuscript is written
entrywise, so the determinant comparison is a single square identity. -/

@[expose] public section

namespace GaugeFloors

open Matrix FixedGridQuantization

private theorem half_lt_sqrt_product {u v : ℝ} (hu : 1 / 2 < u) (hv : 1 / 2 < v) :
    1 / 2 < Real.sqrt u * Real.sqrt v := by
  rw [← Real.sqrt_mul (by linarith : 0 ≤ u), Real.lt_sqrt (by norm_num)]
  have h : (1 / 2 : ℝ) * (1 / 2) < u * v := by gcongr
  nlinarith only [h]

private theorem channel_trace_gap {a b c d : ℝ}
    (ha : 1 / 2 < a) (hb : 1 / 2 < b) (hc : 1 / 2 < c) (hd : 1 / 2 < d) :
    1 < a ^ 2 + b ^ 2 + c ^ 2 + d ^ 2 - 2 * |a * d - b * c| := by
  by_cases h : 0 ≤ a * d - b * c
  · rw [abs_of_nonneg h]
    have hbc : (1 : ℝ) ^ 2 < (b + c) ^ 2 :=
      (sq_lt_sq₀ (by norm_num) (by linarith)).mpr (by linarith)
    nlinarith only [hbc, sq_nonneg (a - d)]
  · rw [abs_of_neg (lt_of_not_ge h)]
    have had : (1 : ℝ) ^ 2 < (a + d) ^ 2 :=
      (sq_lt_sq₀ (by norm_num) (by linarith)).mpr (by linarith)
    nlinarith only [had, sq_nonneg (b - c)]

theorem trace_le_singular_sum (T : M₂) : T 0 0 + T 1 1 ≤ major T + minor T := by
  have h := Complex.re_le_norm (conformal T)
  change T 0 0 + T 1 1 ≤ ‖conformal T‖ at h
  unfold major minor
  linarith [le_abs_self (‖conformal T‖ - ‖anticonformal T‖)]

private theorem positive_gap_of_det_nonneg (X Y : M₂)
    (hX : ∀ i j, 1 / 2 < X i j) (hY : ∀ i j, 1 / 2 < Y i j)
    (hdet : 0 ≤ (X * Y).det) :
    1 < Real.sqrt (major (X * Y)) - Real.sqrt (minor (X * Y)) := by
  let x i j := Real.sqrt (X i j)
  let y i j := Real.sqrt (Y i j)
  have hx i j : x i j ^ 2 = X i j := Real.sq_sqrt (by linarith [hX i j])
  have hy i j : y i j ^ 2 = Y i j := Real.sq_sqrt (by linarith [hY i j])
  let a := x 0 0 * y 0 0
  let b := x 0 1 * y 1 0
  let c := x 1 0 * y 0 1
  let d := x 1 1 * y 1 1
  have htr : (X * Y) 0 0 + (X * Y) 1 1 = a^2 + b^2 + c^2 + d^2 := by
    simp only [a, b, c, d, mul_pow, hx, hy, Matrix.mul_apply, Fin.sum_univ_two]
    ring
  have hsq : (a*d-b*c)^2 - (X * Y).det =
      (x 0 0 * x 1 1 * y 0 1 * y 1 0 - x 0 1 * x 1 0 * y 0 0 * y 1 1)^2 := by
    rw [Matrix.det_mul, Matrix.det_fin_two, Matrix.det_fin_two]
    rw [← hx 0 0, ← hx 0 1, ← hx 1 0, ← hx 1 1, ← hy 0 0, ← hy 0 1, ← hy 1 0, ← hy 1 1]
    dsimp only [a, b, c, d]
    ring
  have hdet_le : Real.sqrt (X * Y).det ≤ |a*d-b*c| := by
    rw [← Real.sqrt_sq_eq_abs]
    apply Real.sqrt_le_sqrt
    linarith only [hsq, sq_nonneg (x 0 0 * x 1 1 * y 0 1 * y 1 0 -
      x 0 1 * x 1 0 * y 0 0 * y 1 1)]
  obtain ⟨hminor, horder, _, hproduct⟩ := hasSpectrum (X * Y)
  have hmajor := hminor.trans horder
  have hroot : Real.sqrt (major (X * Y)) * Real.sqrt (minor (X * Y)) =
      Real.sqrt (X * Y).det := by
    rw [← Real.sqrt_mul hmajor, hproduct, abs_of_nonneg hdet]
  have hgap : 1 < a^2 + b^2 + c^2 + d^2 - 2*|a*d-b*c| :=
    channel_trace_gap (half_lt_sqrt_product (hX 0 0) (hY 0 0))
      (half_lt_sqrt_product (hX 0 1) (hY 1 0))
      (half_lt_sqrt_product (hX 1 0) (hY 0 1))
      (half_lt_sqrt_product (hX 1 1) (hY 1 1))
  apply (sq_lt_sq₀ (by norm_num : (0 : ℝ) ≤ 1)
    (sub_nonneg.mpr (Real.sqrt_le_sqrt horder))).mp
  nlinarith only [hgap, htr, hdet_le, trace_le_singular_sum (X * Y), hroot,
    Real.sq_sqrt hmajor, Real.sq_sqrt hminor]

private def rowSwap : O₂ :=
  ⟨!![0, 1; 1, 0], (Matrix.mem_orthogonalGroup_iff (Fin 2) ℝ).mpr (by
    ext i j
    fin_cases i <;> fin_cases j <;> norm_num [Matrix.mul_apply, Fin.sum_univ_two])⟩

/-- If both exact factors round entirely to +1, their product must satisfy the strict
square-root gap. Swapping rows handles both signs of the determinant. -/
theorem positive_factor_gap (X Y : M₂)
    (hX : ∀ i j, 1 / 2 < X i j) (hY : ∀ i j, 1 / 2 < Y i j) :
    1 < Real.sqrt (major (X * Y)) - Real.sqrt (minor (X * Y)) := by
  by_cases h : 0 ≤ (X * Y).det
  · exact positive_gap_of_det_nonneg X Y hX hY h
  · have hx' (i j) : 1 / 2 < ((rowSwap : M₂) * X) i j := by
      fin_cases i
      · simpa [rowSwap, Matrix.mul_apply, Fin.sum_univ_two] using hX 1 j
      · simpa [rowSwap, Matrix.mul_apply, Fin.sum_univ_two] using hX 0 j
    have hd' : 0 ≤ (((rowSwap : M₂) * X) * Y).det := by
      rw [Matrix.mul_assoc, Matrix.det_mul, show (rowSwap : M₂).det = -1 by
        norm_num [rowSwap, Matrix.det_fin_two]]
      linarith
    have horb : OuterOrbit (X * Y) (((rowSwap : M₂) * X) * Y) :=
      ⟨rowSwap, 1, by simp [Matrix.mul_assoc]⟩
    simpa only [horb.spectrum_eq.1, horb.spectrum_eq.2] using
      positive_gap_of_det_nonneg ((rowSwap : M₂) * X) Y hx' hY hd'

end GaugeFloors

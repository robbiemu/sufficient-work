module

public import WalshSigns.Scan.Outer.Interface
public import Mathlib.Analysis.SpecialFunctions.Trigonometric.Series
import Mathlib.Analysis.SpecialFunctions.Trigonometric.DerivHyp
import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! The cutoff is strict. Even at the cutoff, the exponential on the left of
the estimator inequality still uses the original input coordinate. -/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Outer

open CappedEnergy

def clip (x : ℝ) : ℝ := if |x| < 2 then Real.tanh x else 0

private theorem sinh_bound {x : ℝ} (hx : 0 ≤ x) : Real.sinh x ≤ x * Real.cosh x := by
  rcases hx.eq_or_lt with rfl | hx
  · simp
  obtain ⟨c, hc, hs⟩ := exists_hasDerivAt_eq_slope Real.sinh Real.cosh hx
    Real.continuous_sinh.continuousOn (fun t _ => Real.hasDerivAt_sinh t)
  rw [Real.sinh_zero, sub_zero, sub_zero, eq_div_iff hx.ne'] at hs
  rw [← hs, mul_comm]
  apply mul_le_mul_of_nonneg_left _ hx.le
  exact Real.cosh_le_cosh.mpr (by rw [abs_of_pos hc.1, abs_of_pos hx]; exact hc.2.le)

theorem abs_clip_le (x : ℝ) : |clip x| ≤ |x| := by
  unfold clip
  split
  · rw [Real.tanh_eq_sinh_div_cosh, abs_div, Real.abs_sinh, abs_of_pos (Real.cosh_pos _),
      ← Real.cosh_abs x, div_le_iff₀ (Real.cosh_pos _)]
    exact sinh_bound (abs_nonneg _)
  · rw [abs_zero]
    exact abs_nonneg _

theorem clip_gap (x : ℝ) : Real.exp (-4) ≤ 1 - |clip x| := by
  unfold clip
  split
  next hx =>
    have h₁ : Real.cosh |x| ≤ Real.exp 2 :=
      (le_add_of_nonneg_right (Real.sinh_nonneg_iff.mpr (abs_nonneg x))).trans
        ((Real.cosh_add_sinh |x|).le.trans (Real.exp_le_exp.mpr hx.le))
    have h₂ : Real.exp (-4) * Real.cosh |x| ≤ Real.exp (-|x|) := by
      refine (mul_le_mul_of_nonneg_left h₁ (Real.exp_pos _).le).trans ?_
      rw [← Real.exp_add]
      exact Real.exp_le_exp.mpr (by linarith)
    rw [Real.tanh_eq_sinh_div_cosh, abs_div, Real.abs_sinh, abs_of_pos (Real.cosh_pos _),
      ← Real.cosh_abs x, le_sub_comm, div_le_iff₀ (Real.cosh_pos _)]
    linarith only [h₂, Real.cosh_sub_sinh |x|]
  next =>
    rw [abs_zero, sub_zero]
    exact Real.exp_le_one_iff.mpr (by norm_num)

theorem denominator_ge {x a y : ℝ} (ha : IsSign a) (hy : |y| ≤ 1) :
    Real.exp (-4) ≤ 1 + a * clip x * y := by
  have ht : |a * clip x * y| ≤ |clip x| := by
    rw [abs_mul, ha.abs_mul]
    exact mul_le_of_le_one_right (abs_nonneg _) hy
  linarith only [clip_gap x, (abs_le.mp ht).1]

theorem denominator_pos {x a y : ℝ} (ha : IsSign a) (hy : |y| ≤ 1) :
    0 < 1 + a * clip x * y :=
  (Real.exp_pos _).trans_le (denominator_ge ha hy)

private theorem factor_exp (x : ℝ) {s : ℝ} (hs : IsSign s) :
    Real.exp (s * x) = Real.cosh x * (1 + s * Real.tanh x) := by
  rw [Real.tanh_eq_sinh_div_cosh, mul_add, mul_one, mul_left_comm,
    mul_div_cancel₀ _ (Real.cosh_pos _).ne']
  rcases hs with rfl | rfl
  · simpa only [one_mul] using (Real.cosh_add_sinh x).symm
  · simpa only [neg_one_mul, sub_eq_add_neg] using (Real.cosh_sub_sinh x).symm

/-- Scalar exponential majorization for a final sign. -/
theorem clip_exp (x : ℝ) {s : ℝ} (hs : IsSign s) :
    Real.exp (s * x) ≤ Real.exp (x ^ 2 / 2) * (1 + s * clip x) := by
  have hpos : 0 < 1 + s * clip x := by
    simpa only [mul_one] using denominator_pos (x := x) hs (y := 1) (by norm_num)
  unfold clip at hpos ⊢
  split_ifs at hpos ⊢ with hx
  · rw [factor_exp x hs]
    exact mul_le_mul_of_nonneg_right (Real.cosh_le_exp_half_sq _) hpos.le
  · rw [mul_zero, add_zero, mul_one, Real.exp_le_exp]
    have h : 2 ≤ |x| := le_of_not_gt hx
    have he : s * x ≤ |x| := (le_abs_self _).trans_eq (hs.abs_mul x)
    nlinarith only [he, sq_abs x, mul_le_mul_of_nonneg_right h (abs_nonneg x)]

end WalshSigns.Scan.Outer

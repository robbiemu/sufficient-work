module

public import SharedAxes.Plane.Cost.Definitions
public import SharedAxes.Plane.Cost.Polynomial
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Differentiate the actual row charge before writing the result in terms
of the singular ratio and the tangent. The positive factor `cos x` is
the reciprocal of the manuscript's `sqrt (1 + tan x ^ 2)`. -/

@[expose] public section

noncomputable section

namespace SharedAxes.Plane.Cost

open Real Set

def slope (a r x : ℝ) : ℝ :=
  a * (1 - r ^ 2) * cos x * quartic r (tan x) / sqrt (1 + r ^ 2 * tan x ^ 2) ^ 3

theorem root_pos (r t : ℝ) : 0 < sqrt (1 + r ^ 2 * t ^ 2) :=
  Real.sqrt_pos.2 (by positivity)

private theorem c_hasDerivAt {a b x : ℝ} (hc : 0 < c a b x) :
    HasDerivAt (c a b) (-((a ^ 2 - b ^ 2) * sin x * cos x) / c a b x) x := by
  have hrad : 0 < a ^ 2 * cos x ^ 2 + b ^ 2 * sin x ^ 2 := Real.sqrt_pos.1 hc
  have hrad' := (((Real.hasDerivAt_cos x).pow 2).const_mul (a ^ 2)).add
    (((Real.hasDerivAt_sin x).pow 2).const_mul (b ^ 2))
  refine (hrad'.sqrt hrad.ne').congr_deriv ?_
  change _ / (2 * c a b x) = _
  field_simp [hc.ne']
  ring

private theorem raw_derivative {a b x : ℝ} (hc : 0 < c a b x) :
    HasDerivAt (d a b) ((a ^ 2 - b ^ 2) *
      ((cos x ^ 2 - sin x ^ 2 - sin x * cos x) * c a b x ^ 2 +
        (a * b + (a ^ 2 - b ^ 2) * sin x * cos x) * sin x * cos x) / c a b x ^ 3) x := by
  have hc' := c_hasDerivAt hc
  have hn := (((Real.hasDerivAt_sin x).const_mul (a ^ 2 - b ^ 2)).mul
    (Real.hasDerivAt_cos x)).const_add (a * b)
  have hf := hc'.add (hn.div hc' hc.ne')
  refine ((hf.sub_const (a ^ 2)).sub_const (b ^ 2)).congr_deriv ?_
  simp only [Pi.mul_apply]
  field_simp [hc.ne']
  ring

private theorem normalized_derivative {a r x : ℝ} (ha : 0 < a) (hx : x ∈ Icc 0 (π / 4)) :
    HasDerivAt (d a (a * r)) (slope a r x) x := by
  have hz := cos_pos hx
  have hs : sin x = tan x * cos x := ((eq_div_iff hz.ne').1 (tan_eq_sin_div_cos x)).symm
  have hunit : cos x ^ 2 * (1 + tan x ^ 2) = 1 := by
    have h := sin_sq_add_cos_sq x
    rw [hs] at h
    nlinarith only [h]
  have hroot := root_pos r (tan x)
  have hlength : c a (a * r) x = a * cos x * sqrt (1 + r ^ 2 * tan x ^ 2) := by
    apply (Real.sqrt_eq_iff_eq_sq (by positivity) (by positivity)).2
    rw [mul_pow (a * cos x), Real.sq_sqrt (by positivity), hs]
    ring
  have hnum :
      (cos x ^ 2 - sin x ^ 2 - sin x * cos x) * c a (a * r) x ^ 2 +
        (a * (a * r) + (a ^ 2 - (a * r) ^ 2) * sin x * cos x) * sin x * cos x =
      a ^ 2 * cos x ^ 4 * quartic r (tan x) := by
    rw [c_sq, hs]
    unfold quartic
    linear_combination -(a ^ 2 * r * tan x * cos x ^ 2) * hunit
  refine (raw_derivative (by rw [hlength]; positivity)).congr_deriv ?_
  rw [hnum, hlength]
  unfold slope
  field_simp [ha.ne', hz.ne', hroot.ne']

theorem derivative {a b x : ℝ} (hb : 0 ≤ b) (hba : b < a) (hx : x ∈ Icc 0 (π / 4)) :
    deriv (d a b) x = slope a (b / a) x := by
  have ha := hb.trans_lt hba
  have h := (normalized_derivative (r := b / a) ha hx).deriv
  rwa [show a * (b / a) = b by field_simp] at h

end SharedAxes.Plane.Cost

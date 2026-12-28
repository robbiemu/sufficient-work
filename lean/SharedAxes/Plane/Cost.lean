module

public import SharedAxes.Plane.Cost.Derivative
public import Mathlib.Analysis.Convex.Deriv
import Mathlib.Tactic.Linarith

/-! Shape of the angle cost in Theorem 6. On the open arc the numerator
of the derivative is positive and strictly decreasing, while the positive
denominator increases weakly. The mean value theorems then apply up to
both endpoints, including when the smaller singular value is zero. -/

@[expose] public section

noncomputable section

namespace SharedAxes.Plane

open Real Set

namespace Cost

private theorem coefficient_pos {a r : ℝ} (ha : 0 < a) (hr : 0 ≤ r) (hr' : r < 1) :
    0 < a * (1 - r ^ 2) := by
  apply mul_pos ha
  nlinarith only [mul_pos (sub_pos.mpr hr') (show 0 < 1 + r by linarith)]

private theorem quartic_tan_pos {r x : ℝ} (hr : 0 ≤ r) (hr' : r < 1)
    (hx : x ∈ Ioo 0 (π / 4)) : 0 < quartic r (tan x) :=
  quartic_pos hr hr' ⟨(tan_mem (Ioo_subset_Icc_self hx)).1, tan_lt_one hx⟩

theorem slope_pos {a r x : ℝ} (ha : 0 < a) (hr : 0 ≤ r) (hr' : r < 1)
    (hx : x ∈ Ioo 0 (π / 4)) : 0 < slope a r x :=
  div_pos (mul_pos (mul_pos (coefficient_pos ha hr hr') (cos_pos (Ioo_subset_Icc_self hx)))
    (quartic_tan_pos hr hr' hx)) (pow_pos (root_pos ..) _)

theorem slope_decreasing {a r : ℝ} (ha : 0 < a) (hr : 0 ≤ r) (hr' : r < 1) :
    StrictAntiOn (slope a r) (Ioo 0 (π / 4)) := by
  intro x hx y hy hxy
  have hx' := Ioo_subset_Icc_self hx
  have hy' := Ioo_subset_Icc_self hy
  have ht := tan_increasing hx' hy' hxy
  have hq := quartic_decreasing hr hr' (tan_mem hx') (tan_mem hy') ht
  have hz : cos y ≤ cos x :=
    cos_le_cos_of_nonneg_of_le_pi hx.1.le (by linarith [hy.2, pi_pos]) hxy.le
  have hk := coefficient_pos ha hr hr'
  have hn : a * (1 - r ^ 2) * cos y * quartic r (tan y) <
      a * (1 - r ^ 2) * cos x * quartic r (tan x) := calc
    _ ≤ a * (1 - r ^ 2) * cos x * quartic r (tan y) :=
      mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left hz hk.le) (quartic_tan_pos hr hr' hy).le
    _ < _ := mul_lt_mul_of_pos_left hq (mul_pos hk (cos_pos hx'))
  have hden : sqrt (1 + r ^ 2 * tan x ^ 2) ^ 3 ≤ sqrt (1 + r ^ 2 * tan y ^ 2) ^ 3 := by
    apply pow_le_pow_left₀ (root_pos ..).le
    apply Real.sqrt_le_sqrt
    exact add_le_add_right (mul_le_mul_of_nonneg_left
      (pow_le_pow_left₀ (tan_mem hx').1 ht.le 2) (sq_nonneg r)) 1
  have hdx := pow_pos (root_pos r (tan x)) 3
  exact (div_le_div_of_nonneg_left
    (mul_pos (mul_pos hk (cos_pos hy')) (quartic_tan_pos hr hr' hy)).le hdx hden).trans_lt
    (div_lt_div_of_pos_right hn hdx)

end Cost

theorem d_increasing {a b : ℝ} (hb : 0 ≤ b) (hba : b < a) :
    StrictMonoOn (d a b) (Icc 0 (π / 4)) := by
  apply strictMonoOn_of_deriv_pos (convex_Icc ..) (d_continuous hb hba)
  rw [interior_Icc]
  intro x hx
  rw [Cost.derivative hb hba (Ioo_subset_Icc_self hx)]
  have ha := hb.trans_lt hba
  exact Cost.slope_pos ha (div_nonneg hb ha.le) ((div_lt_one ha).2 hba) hx

theorem d_concave {a b : ℝ} (hb : 0 ≤ b) (hba : b < a) :
    StrictConcaveOn ℝ (Icc 0 (π / 4)) (d a b) := by
  apply StrictAntiOn.strictConcaveOn_of_deriv (convex_Icc ..) (d_continuous hb hba)
  rw [interior_Icc]
  intro x hx y hy hxy
  rw [Cost.derivative hb hba (Ioo_subset_Icc_self hy), Cost.derivative hb hba (Ioo_subset_Icc_self hx)]
  have ha := hb.trans_lt hba
  exact Cost.slope_decreasing ha (div_nonneg hb ha.le) ((div_lt_one ha).2 hba) hx hy hxy

end SharedAxes.Plane

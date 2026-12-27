module

public import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Tactic.FunProp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! The quartic in the normalized cost derivative. Its end value can vanish
at rank one, while its derivative is strictly negative on the whole unit interval. -/

@[expose] public section

noncomputable section

namespace SharedAxes.Plane.Cost

open Set

/-- Numerator polynomial for singular ratio `r` and tangent `t`. -/
def quartic (r t : ℝ) : ℝ :=
  1 - (1 - r) * t + r * (1 - r) * t ^ 3 - r ^ 2 * t ^ 4

private theorem quartic_deriv (r t : ℝ) : deriv (quartic r) t =
    -(1 - r) + t * (3 * (1 - r) * (r * t) - 4 * (r * t) ^ 2) := by
  have hi := hasDerivAt_id t
  have hlin := (hi.const_mul (1 - r)).const_sub 1
  have hcub := (hi.pow 3).const_mul (r * (1 - r))
  have hfour := (hi.pow 4).const_mul (r ^ 2)
  exact (((hlin.add hcub).sub hfour).congr_deriv (by dsimp; ring)).deriv

private theorem quartic_deriv_neg {r t : ℝ} (hr : 0 ≤ r) (hr' : r < 1)
    (ht : t ∈ Icc (0 : ℝ) 1) : deriv (quartic r) t < 0 := by
  rw [quartic_deriv]
  have bound : 3 * (1 - r) * (r * t) - 4 * (r * t) ^ 2 ≤ 9 * (1 - r) ^ 2 / 16 := by
    nlinarith only [sq_nonneg (8 * (r * t) - 3 * (1 - r))]
  have shrink : t * (1 - r) ^ 2 ≤ 1 - r := calc
    t * (1 - r) ^ 2 ≤ (1 - r) ^ 2 := mul_le_of_le_one_left (sq_nonneg _) ht.2
    _ ≤ 1 - r := by nlinarith only [mul_nonneg hr (sub_nonneg.mpr hr'.le)]
  nlinarith only [mul_le_mul_of_nonneg_left bound ht.1, shrink, hr']

theorem quartic_decreasing {r : ℝ} (hr : 0 ≤ r) (hr' : r < 1) :
    StrictAntiOn (quartic r) (Icc 0 1) := by
  apply strictAntiOn_of_deriv_neg (convex_Icc ..) (by unfold quartic; fun_prop)
  exact fun t ht ↦ quartic_deriv_neg hr hr' (interior_subset ht)

theorem quartic_pos {r t : ℝ} (hr : 0 ≤ r) (hr' : r < 1) (ht : t ∈ Ico (0 : ℝ) 1) :
    0 < quartic r t := by
  have hone : quartic r 1 = 2 * r * (1 - r) := by unfold quartic; ring
  calc
    0 ≤ quartic r 1 := hone ▸ mul_nonneg (mul_nonneg (by norm_num) hr) (sub_nonneg.mpr hr'.le)
    _ < quartic r t := quartic_decreasing hr hr' ⟨ht.1, ht.2.le⟩ ⟨zero_le_one, le_rfl⟩ ht.2

end SharedAxes.Plane.Cost

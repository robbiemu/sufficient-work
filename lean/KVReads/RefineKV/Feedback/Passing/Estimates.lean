module

public import KVReads.RefineKV.Feedback.Passing.Totals
import Mathlib.Tactic

/-! Strict rational estimates for the certificate and the refreshed page risks. -/

@[expose] public section

namespace KVReads.RefineKV.Feedback

private theorem afterCommon_bound (c : Coefficients) (z k : ℝ) :
    (afterCommon c z k).bound =
      2 * (64 - k) * (c.n / (z + 64 * c.n) + c.b / (z + k * c.n)) := by
  rw [Totals.bound_eq]
  dsimp [afterCommon]
  rw [show z + k * c.n + (64 - k) * c.n = z + 64 * c.n by ring]
  ring

variable {c : Coefficients}

/-- Seven closed pages in the light head's block are affordable. -/
theorem light_at_57 (hc : CoefficientBounds c) :
    (afterCommon c c.L 57).bound < 1 / 20 := by
  have hT : 0 < c.L + 64 * c.n := by linarith only [hc.L_lower, hc.n_pos]
  have hZ : 0 < c.L + 57 * c.n := by linarith only [hc.L_lower, hc.n_pos]
  have hm : c.n / (c.L + 64 * c.n) < 1 / 307 :=
    (div_lt_iff₀ hT).mpr (by linarith only [hc.L_lower])
  have hd : c.b / (c.L + 57 * c.n) < (92 / 1000) / 300 :=
    (div_lt_iff₀ hZ).mpr (by linarith only [hc.L_lower, hc.b_upper])
  rw [afterCommon_bound]
  linarith only [hm, hd]

/-- Each heavy head gives even its own B pages refreshed risk below 0.00036. -/
theorem heavy_score (hc : CoefficientBounds c) :
    c.n / (c.U + 64 * c.n) + c.b / c.U < 36 / 100000 := by
  have hT : 0 < c.U + 64 * c.n := by linarith only [hc.U_lower, hc.n_pos]
  have hZ : 0 < c.U := by linarith only [hc.U_lower, hc.n_pos]
  have hm : c.n / (c.U + 64 * c.n) < 1 / 3064 :=
    (div_lt_iff₀ hT).mpr (by linarith only [hc.U_lower])
  have hd : c.b / c.U < (92 / 1000) / 3000 :=
    (div_lt_iff₀ hZ).mpr (by linarith only [hc.U_lower, hc.b_upper])
  linarith only [hm, hd]

/-- A heavy head can leave all 64 pages in its block closed. -/
theorem heavy_at_0 (hc : CoefficientBounds c) :
    (afterCommon c c.U 0).bound < 1 / 20 := by
  rw [afterCommon_bound, zero_mul, add_zero, sub_zero]
  linarith only [heavy_score hc]

/-- The refreshed risk of a target page on any light head exceeds 1/315. -/
theorem light_score (hc : CoefficientBounds c) :
    1 / 315 < c.n / (c.L + 64 * c.n) + c.b / c.L := by
  have hT : 0 < c.L + 64 * c.n := by linarith only [hc.L_lower, hc.n_pos]
  have hZ : 0 < c.L := by linarith only [hc.L_lower, hc.n_pos]
  have hm : 1 / 315 < c.n / (c.L + 64 * c.n) :=
    (lt_div_iff₀ hT).mpr (by linarith only [hc.L_upper])
  exact hm.trans (lt_add_of_pos_right _ (div_pos hc.b_pos hZ))

end KVReads.RefineKV.Feedback

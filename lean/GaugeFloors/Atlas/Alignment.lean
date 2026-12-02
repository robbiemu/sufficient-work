module

public import GaugeFloors.Atlas.Data
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum.RealSqrt
import Mathlib.Tactic.Ring

/-! The chart matrices preserve the two spectral coordinates and meet the spectral distance.
These identities hold before imposing any Voronoi inequalities. -/

@[expose] public section

namespace GaugeFloors.Atlas

open FixedGridQuantization Real Matrix

private theorem sq_two : √2 ^ 2 = (2 : ℝ) := Real.sq_sqrt (by norm_num)
private theorem sq_five : √5 ^ 2 = (5 : ℝ) := Real.sq_sqrt (by norm_num)
private theorem sq_ten : √10 ^ 2 = (10 : ℝ) := Real.sq_sqrt (by norm_num)

local macro "chart_identity" : tactic =>
  `(tactic| (ring_nf <;> norm_num [sq_two, sq_five, sq_ten] <;> ring))

theorem target_energy (i : Row) (m d : ℝ) :
    energy (target i m d) = m ^ 2 + d ^ 2 := by
  cases i <;> norm_num [energy_entries, target] <;> chart_identity

theorem target_det (i : Row) (m d : ℝ) :
    (target i m d).det = m*d ∨ (target i m d).det = -(m*d) := by
  cases i <;> norm_num [Matrix.det_fin_two, target] <;>
    first | (left; chart_identity; done) | (right; chart_identity)

theorem target_spectrum (i : Row) {m d : ℝ} (hd : 0 ≤ d) (hm : d ≤ m) :
    HasSpectrum (target i m d) m d := by
  refine ⟨hd, hm, (target_energy i m d).symm, ?_⟩
  have hmd := mul_nonneg (hd.trans hm) hd
  rcases target_det i m d with h | h <;> simp [h, abs_of_nonneg hmd]

/-- The explicit representative realizes equality in the spectral relaxation at its own symbol. -/
theorem target_loss (i : Row) (m d : ℝ) :
    matrixLoss (target i m d) (symbol i) = siteLoss m d (profile i) := by
  rw [siteLoss, (coordinates i).1, (coordinates i).2]
  cases i <;> norm_num [matrixLoss, target, symbol, majorValue, minorValue, Fin.sum_univ_two] <;>
    chart_identity

end GaugeFloors.Atlas

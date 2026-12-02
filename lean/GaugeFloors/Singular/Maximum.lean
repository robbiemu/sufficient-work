module

public import GaugeFloors.Atlas
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum.RealSqrt
import Mathlib.Tactic.Ring

/-! The radius-four site has aligned witnesses both with one invertible
factor and with two singular factors. -/

@[expose] public section

namespace GaugeFloors.Singular

open Matrix FixedGridQuantization

theorem maximum_left_chart {m : ℝ} (h : siteLoss m 0 maximumProfile ≤ siteLoss m 0 (4,0))
    (singularLeft : Bool) :
    ∃ X Y : M₂, (X.det = 0 ↔ singularLeft = true) ∧ Y.det = 0 ∧ HasSpectrum (X*Y) m 0 ∧
      HasProfile (roundMatrix X*roundMatrix Y) maximumProfile ∧
      matrixLoss (X*Y) (roundMatrix X*roundMatrix Y) = siteLoss m 0 maximumProfile := by
  have hm : 3 ≤ m := by
    norm_num [siteLoss, siteMajor, siteMinor, maximumProfile] at h
    linarith only [h]
  let X : M₂ := if singularLeft then .of (fun _ _ ↦ 1) else !![3/2,1;1,3/2]
  let v := if singularLeft then m/4 else m/5
  let Y : M₂ := .of fun _ _ ↦ v
  have hv : 1/2 < v := by cases singularLeft <;> dsimp [v] <;> linarith
  have hxy : X*Y = meanForm m 0 := by
    ext i j
    simp only [Matrix.mul_apply, Fin.sum_univ_two]
    cases singularLeft <;> fin_cases i <;> fin_cases j <;> norm_num [X, Y, v, meanForm] <;> ring
  have hround : roundMatrix X * roundMatrix Y = allMaximum (Fin 2) := by
    ext i j
    simp only [Matrix.mul_apply, Fin.sum_univ_two, roundMatrix_apply]
    change ternary (X i 0) * ternary v + ternary (X i 1) * ternary v = _
    rw [(ternary_eq_one_iff _).mpr hv]
    cases singularLeft <;> fin_cases i <;> norm_num [X, ternary, allMaximum]
  refine ⟨X,Y,?_,?_,?_,?_,?_⟩
  · cases singularLeft <;> norm_num [X, Matrix.det_fin_two]
  · simp [Y, Matrix.det_fin_two]
  · rw [hxy]
    exact meanForm_spectrum le_rfl (by linarith)
  · rw [hround]
    constructor <;> norm_num [maximumProfile, allMaximum, energy_entries, Matrix.det_fin_two]
  · rw [hxy, hround, allMaximum_aligned_loss]
    norm_num [maximumProfile, siteLoss, siteMajor, siteMinor]

end GaugeFloors.Singular

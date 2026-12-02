module

public import GaugeFloors.Rotations.PositiveGap
public import FixedGridQuantization.Channels
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Sharp all-maximum reachability, with an explicit aligned square-root factor. -/

@[expose] public section

namespace GaugeFloors

open Matrix FixedGridQuantization

/-- The symmetric representative with eigenvectors (1,1) and (1,-1). -/
noncomputable def meanForm (m d : ℝ) : M₂ :=
  !![(m+d)/2, (m-d)/2; (m-d)/2, (m+d)/2]

theorem meanForm_spectrum {m d : ℝ} (hd : 0 ≤ d) (hm : d ≤ m) :
    HasSpectrum (meanForm m d) m d := by
  refine ⟨hd, hm, ?_, ?_⟩
  · simp [energy_entries, meanForm]
    ring
  · have h : (meanForm m d).det = m * d := by
      simp [meanForm, Matrix.det_fin_two]
      ring
    rw [h, abs_of_nonneg (mul_nonneg (hd.trans hm) hd)]

theorem meanForm_square (a b : ℝ) :
    meanForm a b * meanForm a b = meanForm (a ^ 2) (b ^ 2) := by
  ext i j
  fin_cases i <;> fin_cases j <;> simp [meanForm, Matrix.mul_apply, Fin.sum_univ_two] <;> ring

theorem allMaximum_aligned_loss (m d : ℝ) :
    matrixLoss (meanForm m d) (allMaximum (Fin 2)) = (m - 4)^2 + d^2 := by
  simp [matrixLoss, meanForm, allMaximum, Fin.sum_univ_two]
  ring

theorem allMaximum_spectrum : HasSpectrum (allMaximum (Fin 2)) 4 0 := by
  refine ⟨by norm_num, by norm_num, ?_, ?_⟩ <;>
    norm_num [energy_entries, Matrix.det_fin_two, allMaximum]

/-- The attainable aligned witness above the sharp threshold. -/
theorem allMaximum_alignment {K : M₂}
    (hg : 1 < Real.sqrt (major K) - Real.sqrt (minor K)) :
    OuterOrbit K (meanForm (major K) (minor K)) ∧
    Attainable (meanForm (major K) (minor K)) (allMaximum (Fin 2)) ∧
    matrixLoss (meanForm (major K) (minor K)) (allMaximum (Fin 2)) =
      (major K - 4)^2 + (minor K)^2 := by
  obtain ⟨hd, hm, _, _⟩ := hasSpectrum K
  refine ⟨outerOrbit_iff_spectrum.mpr (spectrum_iff.mp (meanForm_spectrum hd hm)), ?_,
    allMaximum_aligned_loss _ _⟩
  let H := meanForm (Real.sqrt (major K)) (Real.sqrt (minor K))
  have hH : Above H (1 / 2) := by
    intro i j
    fin_cases i <;> fin_cases j <;> simp [H, meanForm] <;>
      linarith [Real.sqrt_nonneg (minor K)]
  apply (allMaximum_iff_positiveFactors _).mpr
  refine ⟨H, H, ?_, hH, hH⟩
  rw [show H = meanForm _ _ from rfl, meanForm_square, Real.sq_sqrt (hd.trans hm), Real.sq_sqrt hd]

/-- Exact reachability of the positive all-maximum code with free outer rotations. -/
theorem allMaximum_iff_gap (K : M₂) :
    (∃ T, OuterOrbit K T ∧ Attainable T (allMaximum (Fin 2))) ↔
      1 < Real.sqrt (major K) - Real.sqrt (minor K) := by
  constructor
  · rintro ⟨T, horb, h⟩
    obtain ⟨X, Y, hT, hx, hy⟩ := (allMaximum_iff_positiveFactors T).mp h
    simpa only [hT, horb.spectrum_eq.1, horb.spectrum_eq.2] using positive_factor_gap X Y hx hy
  · intro h
    exact ⟨_, (allMaximum_alignment h).1, (allMaximum_alignment h).2.1⟩

end GaugeFloors

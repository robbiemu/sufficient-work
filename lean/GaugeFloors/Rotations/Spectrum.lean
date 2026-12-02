module

public import GaugeFloors.Rotations.Orbit
public import Mathlib.Analysis.Complex.Norm
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! The two real planar singular values, with intrinsic invariant and distance formulas.
The complex coordinates record the conformal and anticonformal parts of a real linear map. -/

@[expose] public section

namespace GaugeFloors

open Matrix FixedGridQuantization

def conformal (M : M₂) : ℂ := ⟨M 0 0 + M 1 1, M 1 0 - M 0 1⟩
def anticonformal (M : M₂) : ℂ := ⟨M 0 0 - M 1 1, M 1 0 + M 0 1⟩

noncomputable def major (M : M₂) : ℝ := (‖conformal M‖ + ‖anticonformal M‖) / 2
noncomputable def minor (M : M₂) : ℝ := |‖conformal M‖ - ‖anticonformal M‖| / 2

/-- Ordered nonnegative singular values, specified by the trace and determinant of the Gram matrix. -/
def HasSpectrum (M : M₂) (m d : ℝ) : Prop :=
  0 ≤ d ∧ d ≤ m ∧ m ^ 2 + d ^ 2 = energy M ∧ m * d = |M.det|

theorem conformal_sq (M : M₂) : ‖conformal M‖ ^ 2 = energy M + 2 * M.det := by
  rw [Complex.sq_norm, Complex.normSq_apply, energy_entries, Matrix.det_fin_two]
  dsimp only [conformal]
  ring

theorem anticonformal_sq (M : M₂) : ‖anticonformal M‖ ^ 2 = energy M - 2 * M.det := by
  rw [Complex.sq_norm, Complex.normSq_apply, energy_entries, Matrix.det_fin_two]
  dsimp only [anticonformal]
  ring

theorem hasSpectrum (M : M₂) : HasSpectrum M (major M) (minor M) := by
  have hp := norm_nonneg (conformal M)
  have hq := norm_nonneg (anticonformal M)
  have hsum : 0 ≤ ‖conformal M‖ + ‖anticonformal M‖ := add_nonneg hp hq
  have hd : (‖conformal M‖ + ‖anticonformal M‖) * (‖conformal M‖ - ‖anticonformal M‖) =
      4 * M.det := by nlinarith only [conformal_sq M, anticonformal_sq M]
  refine ⟨by unfold minor; positivity, ?_, ?_, ?_⟩
  · unfold minor major
    exact div_le_div_of_nonneg_right (abs_le.mpr ⟨by linarith, by linarith⟩) (by norm_num)
  · unfold major minor
    rw [div_pow, div_pow, sq_abs]
    nlinarith only [conformal_sq M, anticonformal_sq M]
  · have habs := congrArg abs hd
    rw [abs_mul, abs_of_nonneg hsum, abs_mul, abs_of_pos (by norm_num : (0 : ℝ) < 4)] at habs
    unfold major minor
    linarith

theorem HasSpectrum.unique {A B : M₂} {m d m' d' : ℝ}
    (h : HasSpectrum A m d) (h' : HasSpectrum B m' d')
    (hE : energy A = energy B) (hD : |A.det| = |B.det|) : m = m' ∧ d = d' := by
  obtain ⟨hd, hdm, he, hp⟩ := h
  obtain ⟨hd', hdm', he', hp'⟩ := h'
  have hsum : m + d = m' + d' := (sq_eq_sq₀ (by linarith) (by linarith)).mp (by nlinarith)
  have hsub : m - d = m' - d' := (sq_eq_sq₀ (by linarith) (by linarith)).mp (by nlinarith)
  exact ⟨by linarith, by linarith⟩

theorem spectrum_iff {M : M₂} {m d : ℝ} :
    HasSpectrum M m d ↔ major M = m ∧ minor M = d :=
  ⟨fun h ↦ (hasSpectrum M).unique h rfl rfl, by rintro ⟨rfl, rfl⟩; exact hasSpectrum M⟩

theorem OuterOrbit.spectrum_eq {K T : M₂} (h : OuterOrbit K T) :
    major T = major K ∧ minor T = minor K := by
  obtain ⟨L, R, rfl⟩ := h
  exact (hasSpectrum _).unique (hasSpectrum _) (energy_rotate L R K) (abs_det_rotate L R K)

theorem conformal_sub (K Z : M₂) : conformal (K - Z) = conformal K - conformal Z := by
  apply Complex.ext <;> simp [conformal] <;> ring

theorem anticonformal_sub (K Z : M₂) :
    anticonformal (K - Z) = anticonformal K - anticonformal Z := by
  apply Complex.ext <;> simp [anticonformal] <;> ring

private theorem norm_diff_sq_le (a b : ℂ) : (‖a‖ - ‖b‖) ^ 2 ≤ ‖a - b‖ ^ 2 := by
  simpa only [sq_abs] using
    (sq_le_sq₀ (abs_nonneg _) (norm_nonneg _)).mpr (abs_norm_sub_norm_le a b)

private theorem abs_diff_sq_le (x y : ℝ) : (|x| - |y|) ^ 2 ≤ (x - y) ^ 2 := by
  have h := abs_norm_sub_norm_le x y
  simp only [Real.norm_eq_abs] at h
  simpa only [sq_abs] using (sq_le_sq₀ (abs_nonneg _) (abs_nonneg _)).mpr h

/-- The planar von Neumann lower bound, valid for all real matrices including repeated or zero
singular values. Taking the difference of the two complex coordinates proves it directly. -/
theorem spectral_lower_bound (K Z : M₂) :
    (major K - major Z) ^ 2 + (minor K - minor Z) ^ 2 ≤ matrixLoss K Z := by
  have he : ‖conformal K - conformal Z‖ ^ 2 + ‖anticonformal K - anticonformal Z‖ ^ 2 =
      2 * matrixLoss K Z := by
    rw [← conformal_sub, ← anticonformal_sub, conformal_sq, anticonformal_sq, loss_eq_energy]
    ring
  have hc := norm_diff_sq_le (conformal K) (conformal Z)
  have ha := norm_diff_sq_le (anticonformal K) (anticonformal Z)
  have habs := abs_diff_sq_le (‖conformal K‖ - ‖anticonformal K‖)
    (‖conformal Z‖ - ‖anticonformal Z‖)
  unfold major minor
  nlinarith only [he, hc, ha, habs]

theorem orbit_spectral_lower_bound {K T : M₂} (h : OuterOrbit K T) (Z : M₂) :
    (major K - major Z) ^ 2 + (minor K - minor Z) ^ 2 ≤ matrixLoss T Z := by
  simpa only [h.spectrum_eq.1, h.spectrum_eq.2] using spectral_lower_bound T Z

end GaugeFloors

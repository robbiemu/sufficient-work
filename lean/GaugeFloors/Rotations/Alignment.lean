module

public import GaugeFloors.Rotations.Spectrum
public import Mathlib.Analysis.SpecialFunctions.Complex.Arg
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! A direct planar SVD and equality in the spectral relaxation for arbitrary real matrices. -/

@[expose] public section

namespace GaugeFloors

open Matrix FixedGridQuantization

def diagonal₂ (m d : ℝ) : M₂ := !![m, 0; 0, d]

private noncomputable def rotationMatrix (θ : ℝ) : M₂ :=
  !![Real.cos θ, -Real.sin θ; Real.sin θ, Real.cos θ]

private noncomputable def rotation (θ : ℝ) : O₂ :=
  ⟨rotationMatrix θ, (Matrix.mem_orthogonalGroup_iff (Fin 2) ℝ).mpr (by
    ext i j
    fin_cases i <;> fin_cases j <;>
      simp [rotationMatrix, Matrix.mul_apply, Fin.sum_univ_two] <;>
      nlinarith only [Real.sin_sq_add_cos_sq θ])⟩

private def reflection : O₂ :=
  ⟨diagonal₂ 1 (-1), (Matrix.mem_orthogonalGroup_iff (Fin 2) ℝ).mpr (by
    ext i j
    fin_cases i <;> fin_cases j <;>
      norm_num [diagonal₂, Matrix.mul_apply, Fin.sum_univ_two])⟩

theorem eq_of_planar_coordinates {M N : M₂}
    (hc : conformal M = conformal N) (ha : anticonformal M = anticonformal N) : M = N := by
  have h₁ := congrArg Complex.re hc
  have h₂ := congrArg Complex.im hc
  have h₃ := congrArg Complex.re ha
  have h₄ := congrArg Complex.im ha
  dsimp only [conformal, anticonformal] at h₁ h₂ h₃ h₄
  ext i j
  fin_cases i <;> fin_cases j
  · change M 0 0 = N 0 0
    linarith
  · change M 0 1 = N 0 1
    linarith
  · change M 1 0 = N 1 0
    linarith
  · change M 1 1 = N 1 1
    linarith

private theorem conformal_rotated_diagonal (θ φ s t : ℝ) :
    conformal (rotationMatrix θ * diagonal₂ s t * (rotationMatrix φ)ᵀ) =
      ⟨(s + t) * Real.cos (θ - φ), (s + t) * Real.sin (θ - φ)⟩ := by
  apply Complex.ext <;>
    simp [conformal, rotationMatrix, diagonal₂, Matrix.mul_apply, Fin.sum_univ_two,
      Real.cos_sub, Real.sin_sub] <;> ring

private theorem anticonformal_rotated_diagonal (θ φ s t : ℝ) :
    anticonformal (rotationMatrix θ * diagonal₂ s t * (rotationMatrix φ)ᵀ) =
      ⟨(s - t) * Real.cos (θ + φ), (s - t) * Real.sin (θ + φ)⟩ := by
  apply Complex.ext <;>
    simp [anticonformal, rotationMatrix, diagonal₂, Matrix.mul_apply, Fin.sum_univ_two,
      Real.cos_add, Real.sin_add] <;> ring

private theorem signed_svd (M : M₂) :
    OuterOrbit (diagonal₂ (major M) ((‖conformal M‖ - ‖anticonformal M‖) / 2)) M := by
  let θ := ((conformal M).arg + (anticonformal M).arg) / 2
  let φ := ((anticonformal M).arg - (conformal M).arg) / 2
  let t := (‖conformal M‖ - ‖anticonformal M‖) / 2
  have hθφ : θ - φ = (conformal M).arg := by dsimp [θ, φ]; ring
  have hθφ' : θ + φ = (anticonformal M).arg := by dsimp [θ, φ]; ring
  have ht : major M + t = ‖conformal M‖ := by dsimp [major, t]; ring
  have ht' : major M - t = ‖anticonformal M‖ := by dsimp [major, t]; ring
  refine ⟨rotation θ, rotation φ, eq_of_planar_coordinates ?_ ?_⟩
  · change conformal M = conformal (rotationMatrix θ * diagonal₂ (major M) t * (rotationMatrix φ)ᵀ)
    rw [conformal_rotated_diagonal, hθφ, ht, Complex.norm_mul_cos_arg, Complex.norm_mul_sin_arg]
  · change anticonformal M =
      anticonformal (rotationMatrix θ * diagonal₂ (major M) t * (rotationMatrix φ)ᵀ)
    rw [anticonformal_rotated_diagonal, hθφ', ht', Complex.norm_mul_cos_arg,
      Complex.norm_mul_sin_arg]

private theorem diagonal_abs_orbit (s t : ℝ) :
    OuterOrbit (diagonal₂ s |t|) (diagonal₂ s t) := by
  by_cases h : 0 ≤ t
  · rw [abs_of_nonneg h]
  · rw [abs_of_neg (lt_of_not_ge h)]
    refine ⟨1, reflection, ?_⟩
    change diagonal₂ s t = 1 * diagonal₂ s (-t) * (diagonal₂ 1 (-1))ᵀ
    ext i j
    fin_cases i <;> fin_cases j <;> simp [diagonal₂, Matrix.mul_apply, Fin.sum_univ_two]

/-- An actual singular value decomposition: the sorted nonnegative diagonal lies on the
two-sided orthogonal orbit of the original matrix. The construction covers singular matrices. -/
theorem singular_decomposition (M : M₂) : OuterOrbit (diagonal₂ (major M) (minor M)) M := by
  have h := diagonal_abs_orbit (major M) ((‖conformal M‖ - ‖anticonformal M‖) / 2)
  rw [abs_div, abs_of_pos (by norm_num : (0 : ℝ) < 2)] at h
  exact h.trans (signed_svd M)

theorem outerOrbit_iff_spectrum {K T : M₂} :
    OuterOrbit K T ↔ major T = major K ∧ minor T = minor K := by
  refine ⟨fun h ↦ h.spectrum_eq, ?_⟩
  rintro ⟨hm, hd⟩
  have h := singular_decomposition T
  rw [hm, hd] at h
  exact (singular_decomposition K).symm.trans h

theorem outerOrbit_of_invariants {K T : M₂}
    (he : energy T = energy K) (hd : |T.det| = |K.det|) : OuterOrbit K T :=
  outerOrbit_iff_spectrum.mpr ((hasSpectrum T).unique (hasSpectrum K) he hd)

theorem loss_diagonal (m d l v : ℝ) :
    matrixLoss (diagonal₂ m d) (diagonal₂ l v) = (m - l) ^ 2 + (d - v) ^ 2 := by
  simp [matrixLoss, diagonal₂, Fin.sum_univ_two]

/-- Ordered singular directions can be aligned with any real code product. This is the exact
minimum over the outer orbit for the spectral relaxation. -/
theorem spectral_alignment (K Z : M₂) :
    ∃ T, OuterOrbit K T ∧
      matrixLoss T Z = (major K - major Z) ^ 2 + (minor K - minor Z) ^ 2 := by
  obtain ⟨L, R, hZ⟩ := singular_decomposition Z
  let D := diagonal₂ (major K) (minor K)
  refine ⟨(L : M₂) * D * (R : M₂)ᵀ,
    (singular_decomposition K).symm.trans ⟨L, R, rfl⟩, ?_⟩
  calc
    matrixLoss ((L : M₂) * D * (R : M₂)ᵀ) Z =
        matrixLoss ((L : M₂) * D * (R : M₂)ᵀ)
          ((L : M₂) * diagonal₂ (major Z) (minor Z) * (R : M₂)ᵀ) :=
      congrArg (matrixLoss _) hZ
    _ = _ := (loss_rotate L R _ _).trans (loss_diagonal _ _ _ _)

end GaugeFloors

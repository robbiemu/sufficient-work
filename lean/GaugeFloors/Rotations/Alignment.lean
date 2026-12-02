module

public import GaugeFloors.Rotations.Spectrum
public import GaugeFloors.NestedDeterministic.Decomposition
import Mathlib.Tactic.FinCases

/-! The planar specialization of the SVD and equality in the spectral relaxation for arbitrary real matrices. -/

@[expose] public section

namespace GaugeFloors

open Matrix FixedGridQuantization

def diagonal₂ (m d : ℝ) : M₂ := !![m, 0; 0, d]

theorem planar_singular_values (K : M₂) :
    major K = matrixSingularValue K 0 ∧ minor K = matrixSingularValue K 1 := by
  apply spectrum_iff.mp
  refine ⟨matrixSingularValue_nonneg K 1,
    (Matrix.toEuclideanLin K).singularValues_antitone (Nat.zero_le 1), ?_, ?_⟩
  · rw [energy_entries]
    simpa [NestedDeterministic.frobeniusSquare, Fin.sum_univ_two, add_assoc] using
      (NestedDeterministic.frobenius_singular K).symm
  · simpa using (abs_det_eq_leading_mul_tail K).symm

/-- The sorted nonnegative diagonal is on the two-sided orthogonal orbit, including
when either singular value is zero. -/
theorem singular_decomposition (M : M₂) : OuterOrbit (diagonal₂ (major M) (minor M)) M := by
  obtain ⟨L, R, he⟩ := NestedDeterministic.orthogonal_decomposition_all M
  refine ⟨L, R, ?_⟩
  have hD : diagonal (fun i : Fin 2 ↦ matrixSingularValue M i) = diagonal₂ (major M) (minor M) := by
    obtain ⟨hm, hd⟩ := planar_singular_values M
    ext i j
    fin_cases i <;> fin_cases j <;> simp [diagonal₂, hm, hd]
  simpa only [hD] using he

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

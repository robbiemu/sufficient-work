module

public import SharedAxes.Bases
import Mathlib.Tactic.FinCases

/-! A common eigenbasis can also make the range of the supplied left factor coordinate. -/

@[expose] public section

namespace SharedAxes

open Matrix LinearMap

variable {m k a b : ℕ}

/-- The orthogonal range projector fixes the left factor and itself factors through it. -/
theorem range_projector (A : Matrix (Fin m) (Fin k) ℝ) :
    ∃ (E : Matrix (Fin m) (Fin m) ℝ) (J : Matrix (Fin k) (Fin m) ℝ),
      E.IsHermitian ∧ E * A = A ∧ A * J = E := by
  let F := A.toEuclideanLin
  let S := F.range
  obtain ⟨s, hs⟩ := F.rangeRestrict.exists_rightInverse_of_surjective
    (range_eq_top.mpr F.surjective_rangeRestrict)
  let E := Matrix.toEuclideanLin.symm S.starProjection.toLinearMap
  let J := Matrix.toEuclideanLin.symm (s.comp S.orthogonalProjectionOnto.toLinearMap)
  have he : E.toEuclideanLin = S.starProjection.toLinearMap := Matrix.toEuclideanLin.apply_symm_apply _
  have hj : J.toEuclideanLin = s.comp S.orthogonalProjectionOnto.toLinearMap :=
    Matrix.toEuclideanLin.apply_symm_apply _
  refine ⟨E, J, isSymmetric_toEuclideanLin_iff.mp (he ▸ S.starProjection_isSymmetric), ?_, ?_⟩
  · apply Matrix.toEuclideanLin.injective
    change (E * A).toLpLin 2 2 = F
    rw [toLpLin_mul_same]
    change E.toEuclideanLin ∘ₗ F = F
    rw [he]
    apply LinearMap.ext
    intro v
    exact S.starProjection_eq_self_iff.mpr (mem_range_self F v)
  · apply Matrix.toEuclideanLin.injective
    change (A * J).toLpLin 2 2 = E.toEuclideanLin
    rw [toLpLin_mul_same]
    change F ∘ₗ J.toEuclideanLin = E.toEuclideanLin
    rw [he, hj]
    apply LinearMap.ext
    intro v
    exact congrArg Subtype.val (LinearMap.congr_fun hs (S.orthogonalProjectionOnto v))

theorem commute_projector_gram {E : Matrix (Fin m) (Fin m) ℝ}
    {A : Matrix (Fin m) (Fin k) ℝ} (hE : E.IsHermitian) (hEA : E * A = A)
    (B : Matrix (Fin k) (Fin a) ℝ) : Commute E (gram (A * B)) := by
  have h : E * gram (A * B) = gram (A * B) := by simp only [gram, ← Matrix.mul_assoc, hEA]
  have ht := congrArg Matrix.transpose h
  rw [transpose_mul, (gram_hermitian _).isSymm.eq, hE.isSymm.eq] at ht
  exact h.trans ht.symm

theorem image_equations {A : Matrix (Fin m) (Fin k) ℝ}
    {E : Matrix (Fin m) (Fin m) ℝ} {J : Matrix (Fin k) (Fin m) ℝ}
    (hEA : E * A = A) (hJ : A * J = E) (P : Axes m) (he : (inBasis P E).IsDiag) :
    diagonal (diag (inBasis P E)) * (P.valᵀ * A) = P.valᵀ * A ∧
      (P.valᵀ * A) * (J * P.val) = diagonal (diag (inBasis P E)) := by
  have hd : diagonal (diag (inBasis P E)) = inBasis P E := he.diagonal_diag
  constructor
  · rw [hd]
    simp only [inBasis, Matrix.mul_assoc, ← Matrix.mul_assoc P.val P.valᵀ,
      axes_mul_transpose, Matrix.one_mul, hEA]
  · rw [hd]
    simp only [inBasis, Matrix.mul_assoc, ← Matrix.mul_assoc A J, hJ]

/-- Diagonalize the two Grams together with the range projector. The two equations with
`diagonal d` express that the rotated left factor has exactly that coordinate range. -/
theorem common_image_axes (A : Matrix (Fin m) (Fin k) ℝ) (B : Matrix (Fin k) (Fin a) ℝ)
    (D : Matrix (Fin k) (Fin b) ℝ) (hc : Commute (gram (A * B)) (gram (A * D))) :
    ∃ (P : Axes m) (d : Fin m → ℝ) (H : Matrix (Fin k) (Fin m) ℝ),
      (inBasis P (gram (A * B))).IsDiag ∧ (inBasis P (gram (A * D))).IsDiag ∧
      diagonal d * (P.valᵀ * A) = P.valᵀ * A ∧ (P.valᵀ * A) * H = diagonal d := by
  obtain ⟨E, J, hE, hEA, hJ⟩ := range_projector A
  let f : Fin 3 → Matrix (Fin m) (Fin m) ℝ := ![gram (A * B), gram (A * D), E]
  have heB := commute_projector_gram hE hEA B
  have heD := commute_projector_gram hE hEA D
  have hf (i : Fin 3) : (f i).IsHermitian := by
    fin_cases i <;> first | exact gram_hermitian _ | exact hE
  have hfcomm (i j : Fin 3) : Commute (f i) (f j) := by
    fin_cases i <;> fin_cases j <;> first
      | exact Commute.refl _ | exact hc | exact hc.symm | exact heB | exact heB.symm
      | exact heD | exact heD.symm
  obtain ⟨P, hp⟩ := exists_common_diagonal_family f hf hfcomm
  exact ⟨P, diag (inBasis P E), J * P.val, hp 0, hp 1, image_equations hEA hJ P (hp 2)⟩

end SharedAxes

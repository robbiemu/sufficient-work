module

public import SharedAxes.Plane.Spectrum
public import Mathlib.Data.Matrix.ColumnRowPartitioned
import Mathlib.Tactic.FinCases

/-! The joint output image and the strict singular-value gaps in the noncommuting plane. -/

@[expose] public section

namespace SharedAxes.Plane

open Matrix

variable {m n k r : ℕ}

/-- The dimension of the image of the horizontal concatenation of the two products. -/
noncomputable def jointRank (C : Matrix (Fin m) (Fin n) ℝ) (D : Matrix (Fin m) (Fin k) ℝ) : ℕ :=
  Module.finrank ℝ (LinearMap.range (fromCols C D).toEuclideanLin)

/-- An orthonormal frame for the plane jointly spanned by the columns of the two matrices. -/
structure Frame (C : Matrix (Fin m) (Fin n) ℝ) (D : Matrix (Fin m) (Fin k) ℝ) where
  U : Matrix (Fin m) (Fin 2) ℝ
  iso : Uᵀ * U = 1
  first : U * (Uᵀ * C) = C
  second : U * (Uᵀ * D) = D
  span : ∀ E : Matrix (Fin m) (Fin m) ℝ, E * C = C → E * D = D → E * U = U

private theorem fixes_range {ι : Type*} [Fintype ι] [DecidableEq ι]
    (E : Matrix (Fin m) (Fin m) ℝ) (T : Matrix (Fin m) ι ℝ) :
    E * T = T ↔ ∀ x ∈ LinearMap.range T.toEuclideanLin, E.toEuclideanLin x = x := by
  constructor
  · rintro h _ ⟨v, rfl⟩
    simpa only [toLpLin_mul_same, LinearMap.comp_apply] using
      congrArg (fun A : Matrix (Fin m) ι ℝ ↦ A.toLpLin 2 2 v) h
  · intro h
    apply (toLpLin 2 2).injective
    rw [toLpLin_mul_same]
    exact LinearMap.ext fun x ↦ h _ (LinearMap.mem_range_self _ x)

/-- In every dimension the coordinate embedding of an orthonormal basis has
the same image as the joined matrix. Its orthogonal projector fixes both blocks. -/
private theorem joint_basis (C : Matrix (Fin m) (Fin n) ℝ) (D : Matrix (Fin m) (Fin k) ℝ)
    (h : jointRank C D = r) :
    ∃ U : Matrix (Fin m) (Fin r) ℝ, Uᵀ * U = 1 ∧ U * (Uᵀ * C) = C ∧ U * (Uᵀ * D) = D ∧
      ∀ E : Matrix (Fin m) (Fin m) ℝ, E * C = C → E * D = D → E * U = U := by
  let S := LinearMap.range (fromCols C D).toEuclideanLin
  let b := (stdOrthonormalBasis ℝ S).reindex (finCongr h)
  let f := S.subtypeₗᵢ.comp b.repr.symm.toLinearIsometry
  let U := Matrix.toEuclideanLin.symm f.toLinearMap
  have hU : U.toEuclideanLin = f.toLinearMap := Matrix.toEuclideanLin.apply_symm_apply _
  have hrange : LinearMap.range U.toEuclideanLin = S := by
    rw [hU]
    change LinearMap.range (S.subtype.comp b.repr.symm.toLinearEquiv.toLinearMap) = S
    rw [LinearEquiv.range_comp, Submodule.range_subtype]
  have hfix (E : Matrix (Fin m) (Fin m) ℝ) : E * U = U ↔ E * C = C ∧ E * D = D := calc
    E * U = U ↔ E * fromCols C D = fromCols C D := by rw [fixes_range, fixes_range, hrange]
    _ ↔ _ := by rw [mul_fromCols, fromCols_ext_iff]
  have hiso : Uᵀ * U = 1 := by
    apply (toLpLin 2 2).injective
    rw [toLpLin_mul_same, toLpLin_one]
    change Uᵀ.toEuclideanLin ∘ₗ U.toEuclideanLin = _
    rw [← U.conjTranspose_eq_transpose_of_trivial, U.toEuclideanLin_conjTranspose_eq_adjoint, hU]
    exact f.adjoint_comp_self'
  have hproj := (hfix (U * Uᵀ)).mp (by rw [Matrix.mul_assoc, hiso, Matrix.mul_one])
  exact ⟨U, hiso, (Matrix.mul_assoc ..).symm.trans hproj.1,
    (Matrix.mul_assoc ..).symm.trans hproj.2, fun E hC hD ↦ (hfix E).mpr ⟨hC, hD⟩⟩

/-- Choose orthonormal coordinates on the joint output plane. -/
theorem frame (C : Matrix (Fin m) (Fin n) ℝ) (D : Matrix (Fin m) (Fin k) ℝ)
    (h : jointRank C D = 2) : Nonempty (Frame C D) := by
  obtain ⟨U, hi, hC, hD, hs⟩ := joint_basis C D h
  exact ⟨⟨U, hi, hC, hD, hs⟩⟩

/-- Conjugating by a rectangular isometry preserves products on its image. -/
private theorem lift_commute (U : Matrix (Fin m) (Fin r) ℝ) (hU : Uᵀ * U = 1)
    (A : Matrix (Fin r) (Fin n) ℝ) (B : Matrix (Fin r) (Fin k) ℝ)
    (h : Commute (gram A) (gram B)) : Commute (gram (U * A)) (gram (U * B)) := by
  have lift {p q : ℕ} (X : Matrix (Fin r) (Fin p) ℝ) (Y : Matrix (Fin r) (Fin q) ℝ) :
      gram (U * X) * gram (U * Y) = U * (gram X * gram Y) * Uᵀ := by
    simp only [gram, transpose_mul, Matrix.mul_assoc, ← Matrix.mul_assoc Uᵀ U, hU, Matrix.one_mul]
  rw [commute_iff_eq, lift, lift, h.eq]

/-- A joint image of dimension zero or one has commuting output Grams. -/
theorem commute_low (C : Matrix (Fin m) (Fin n) ℝ) (D : Matrix (Fin m) (Fin k) ℝ)
    (h : jointRank C D ≤ 1) : Commute (gram C) (gram D) := by
  obtain ⟨U, hi, hC, hD, _⟩ := joint_basis C D (r := jointRank C D) rfl
  let _ : Subsingleton (Fin (jointRank C D)) := Fin.subsingleton_iff_le_one.mpr h
  have hc := commute_diagonal (diag (gram (Uᵀ * C))) (diag (gram (Uᵀ * D)))
  simp only [(isDiag_of_subsingleton _).diagonal_diag] at hc
  simpa only [hC, hD] using lift_commute U hi _ _ hc

private theorem scalar_gram {A : Matrix (Fin 2) (Fin n) ℝ} (s : Spectrum A) (h : s.b = s.a) :
    gram A = s.a ^ 2 • 1 := by
  apply inBasis_injective s.axes
  rw [s.eq, h]
  have hd : ![s.a ^ 2, s.a ^ 2] = fun _ : Fin 2 ↦ s.a ^ 2 := by funext i; fin_cases i <;> rfl
  rw [hd, ← smul_one_eq_diagonal]
  simp only [inBasis, Matrix.mul_smul, Matrix.smul_mul, Matrix.mul_one, axes_transpose_mul]

/-- If either restricted Gram is scalar, both Grams commute after embedding.
Thus noncommutation forces a strict gap in each ordered singular spectrum. -/
theorem strict_spectra {C : Matrix (Fin m) (Fin n) ℝ} {D : Matrix (Fin m) (Fin k) ℝ}
    (f : Frame C D) (h : ¬ Commute (gram C) (gram D))
    (s : Spectrum (f.Uᵀ * C)) (t : Spectrum (f.Uᵀ * D)) : s.b < s.a ∧ t.b < t.a := by
  have hc : ¬ Commute (gram (f.Uᵀ * C)) (gram (f.Uᵀ * D)) := fun he ↦ h (by
    simpa only [f.first, f.second] using lift_commute f.U f.iso _ _ he)
  constructor
  · apply lt_of_le_of_ne s.ordered
    intro he
    apply hc
    rw [scalar_gram s he]
    exact (Commute.one_left _).smul_left _
  · apply lt_of_le_of_ne t.ordered
    intro he
    apply hc
    rw [scalar_gram t he]
    exact (Commute.one_right _).smul_right _

end SharedAxes.Plane

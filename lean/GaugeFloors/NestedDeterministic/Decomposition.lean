module

public import GaugeFloors.SpectralFloor
public import Mathlib.LinearAlgebra.UnitaryGroup
import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.Tactic.FieldSimp

/-! Every square matrix has an orthogonal decomposition with the singular values
of Mathlib in their original decreasing order. -/

@[expose] public section

namespace GaugeFloors.NestedDeterministic

open Matrix
open scoped BigOperators

variable {N : ℕ}

/-- An ordered square singular value decomposition, also for rank-deficient matrices.
On the nonzero singular subspace the left vectors are the normalized images of the right
vectors. Extend them to an orthonormal basis on the remaining coordinates. -/
theorem orthogonal_decomposition_all (K : Matrix (Fin N) (Fin N) ℝ) :
    ∃ L R : orthogonalGroup (Fin N) ℝ,
      K = (L : Matrix _ _ ℝ) * diagonal (fun i : Fin N ↦ matrixSingularValue K i) * (R : Matrix _ _ ℝ)ᵀ := by
  classical
  let f := Matrix.toEuclideanLin K
  let h := f.isSymmetric_adjoint_comp_self
  have hdim : Module.finrank ℝ (EuclideanSpace ℝ (Fin N)) = N := by simp
  let b := h.eigenvectorBasis hdim
  let σ (j : Fin N) := matrixSingularValue K j
  have he (i j : Fin N) : inner ℝ (f (b i)) (f (b j)) = σ i ^ 2 * inner ℝ (b i) (b j) := by
    rw [← LinearMap.adjoint_inner_left]
    have hv : f.adjoint (f (b i)) = (σ i)^2 • b i := by
      change (f.adjoint ∘ₗ f) (b i) = (f.singularValues i)^2 • b i
      rw [f.sq_singularValues_fin hdim i]
      exact h.apply_eigenvectorBasis hdim i
    rw [hv, real_inner_smul_left]
  let s : Set (Fin N) := {i | σ i ≠ 0}
  let w (i : Fin N) := (σ i)⁻¹ • f (b i)
  have hw : Orthonormal ℝ (s.domRestrict w) := by
    rw [orthonormal_iff_ite]
    intro i j
    change inner ℝ ((σ i)⁻¹ • f (b i)) ((σ j)⁻¹ • f (b j)) = _
    rw [real_inner_smul_left, real_inner_smul_right, he, orthonormal_iff_ite.mp b.orthonormal]
    by_cases hij : i = j
    · subst j
      have hi : σ i ≠ 0 := i.property
      simp
      field_simp [hi]
    · have hc : (i : Fin N) ≠ (j : Fin N) := fun hh ↦ hij (Subtype.ext hh)
      rw [ite_eq_right_iff.mpr fun h ↦ (hc h).elim, ite_eq_right_iff.mpr fun h ↦ (hij h).elim]
      simp
  obtain ⟨a, ha⟩ := hw.exists_orthonormalBasis_extension_of_card_eq (by simp)
  have hmap (j : Fin N) : f (b j) = σ j • a j := by
    by_cases hj : σ j = 0
    · rw [hj, zero_smul]
      apply (inner_self_eq_zero (𝕜 := ℝ)).mp
      rw [he, hj]
      simp
    · rw [ha j hj]
      simp [w, smul_smul, hj]
  let V := (EuclideanSpace.basisFun (Fin N) ℝ).toBasis.toMatrix b.toBasis
  let U := (EuclideanSpace.basisFun (Fin N) ℝ).toBasis.toMatrix a.toBasis
  have hV := (EuclideanSpace.basisFun (Fin N) ℝ).toMatrix_orthonormalBasis_mem_orthogonal b
  have hU := (EuclideanSpace.basisFun (Fin N) ℝ).toMatrix_orthonormalBasis_mem_orthogonal a
  have hrow : V * Vᵀ = 1 := (mem_orthogonalGroup_iff (Fin N) ℝ).mp hV
  have hrelation : K * V = U * diagonal σ := by
    ext i j
    rw [Matrix.mul_diagonal, mul_comm]
    exact congrArg (fun v : EuclideanSpace ℝ (Fin N) ↦ v i) (hmap j)
  refine ⟨⟨U,hU⟩, ⟨V,hV⟩, ?_⟩
  change K = U * diagonal σ * Vᵀ
  rw [← hrelation, Matrix.mul_assoc, hrow, Matrix.mul_one]

/-- The invertible input specialization used in the in-range theorem. -/
theorem orthogonal_decomposition (K : Matrix (Fin N) (Fin N) ℝ) (_hK : IsUnit K) :
    ∃ L R : orthogonalGroup (Fin N) ℝ,
      K = (L : Matrix _ _ ℝ) * diagonal (fun i : Fin N ↦ matrixSingularValue K i) * (R : Matrix _ _ ℝ)ᵀ :=
  orthogonal_decomposition_all K

noncomputable def frobeniusSquare (K : Matrix (Fin N) (Fin N) ℝ) : ℝ := ∑ i, ∑ j, K i j ^ 2

theorem frobenius_singular (K : Matrix (Fin N) (Fin N) ℝ) :
    frobeniusSquare K = ∑ i : Fin N, matrixSingularValue K i ^ 2 := by
  have he : frobeniusSquare K = (K * Kᵀ).trace := by
    simp [frobeniusSquare, Matrix.trace, Matrix.mul_apply, sq]
  obtain ⟨U, V, h⟩ := orthogonal_decomposition_all K
  let σ (i : Fin N) := matrixSingularValue K i
  have hU := (mem_orthogonalGroup_iff' _ ℝ).mp U.property
  have hV := (mem_orthogonalGroup_iff' _ ℝ).mp V.property
  have hgram : K * Kᵀ = U.val * diagonal (fun i ↦ σ i * σ i) * U.valᵀ := by
    change K = U.val * diagonal σ * V.valᵀ at h
    conv_lhs => rw [h]
    simp only [Matrix.transpose_mul, Matrix.transpose_transpose, Matrix.diagonal_transpose,
      Matrix.mul_assoc, ← Matrix.mul_assoc V.valᵀ V.val, hV, Matrix.one_mul,
      ← Matrix.mul_assoc (diagonal σ), Matrix.diagonal_mul_diagonal]
  rw [he, hgram, Matrix.trace_mul_cycle, hU, Matrix.one_mul, Matrix.trace_diagonal]
  simp only [σ, sq]

end GaugeFloors.NestedDeterministic

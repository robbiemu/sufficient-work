module

public import Mathlib.Analysis.InnerProductSpace.GramMatrix
public import Mathlib.Analysis.Matrix.Order
public import Mathlib.LinearAlgebra.Matrix.Rank

/-! Residual Gram realizations in a specified, finite-dimensional real inner-product space. -/

@[expose] public section

open scoped InnerProductSpace MatrixOrder
open Module Matrix

namespace GradientSelection.Conditioned

variable {I E W : Type*} [Fintype I]
  [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]
  [NormedAddCommGroup W] [InnerProductSpace ℝ W] [FiniteDimensional ℝ W]

/-- Pad orthonormal coordinates by zero to embed a space of smaller dimension. -/
noncomputable def isometryOfFinrankLE (h : finrank ℝ E ≤ finrank ℝ W) : E →ₗᵢ[ℝ] W :=
  (stdOrthonormalBasis ℝ W).repr.symm.toLinearIsometry.comp <|
    (LinearIsometry.piLpExtendByZero 2 ℝ ℝ (Fin.castLEEmb h)).comp
      (stdOrthonormalBasis ℝ E).repr.toLinearIsometry

theorem gram_rank_le (z : I → W) : (gram ℝ z).rank ≤ finrank ℝ W := by
  classical
  rw [gram_eq_conjTranspose_mul (stdOrthonormalBasis ℝ W) z, rank_conjTranspose_mul_self]
  exact (rank_le_card_height _).trans (Fintype.card_fin _).le

/-- A real positive semidefinite matrix is realizable in the *given* common residual space
exactly when its rank fits, including dimension zero. -/
theorem exists_gram_iff (K : Matrix I I ℝ) :
    (∃ z : I → W, gram ℝ z = K) ↔ K.PosSemidef ∧ K.rank ≤ finrank ℝ W := by
  classical
  constructor
  · rintro ⟨z, rfl⟩
    exact ⟨posSemidef_gram ℝ z, gram_rank_le z⟩
  · rintro ⟨hpsd, hrank⟩
    obtain ⟨B, hB⟩ := CStarAlgebra.nonneg_iff_eq_star_mul_self.mp hpsd.nonneg
    let coord := WithLp.linearEquiv 2 ℝ (I → ℝ)
    let column (i : I) : EuclideanSpace ℝ I := coord.symm (B.col i)
    let U := Submodule.span ℝ (Set.range column)
    have hgram : gram ℝ column = K := by
      ext i j
      rw [hB, gram_apply, EuclideanSpace.inner_eq_star_dotProduct]
      simp [column, coord, dotProduct, Matrix.mul_apply, Matrix.star_eq_conjTranspose, mul_comm]
    have hmap : U.map coord.toLinearMap = Submodule.span ℝ (Set.range B.col) := by
      rw [Submodule.map_span, ← Set.range_comp]
      rfl
    have hdim : finrank ℝ U ≤ finrank ℝ W := by
      rw [← coord.finrank_map_eq U, hmap, ← B.rank_eq_finrank_span_cols,
        ← rank_conjTranspose_mul_self B]
      exact hB ▸ hrank
    let embed : U →ₗᵢ[ℝ] W := isometryOfFinrankLE hdim
    let u (i : I) : U := ⟨column i, Submodule.subset_span (Set.mem_range_self i)⟩
    refine ⟨fun i ↦ embed (u i), ?_⟩
    ext i j
    rw [gram_apply, embed.inner_map_map]
    exact congrFun (congrFun hgram i) j

end GradientSelection.Conditioned

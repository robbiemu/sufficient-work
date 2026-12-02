module

public import GradientSelection.Pairwise.Observations
public import Mathlib.Analysis.InnerProductSpace.Adjoint

/-! Affine gradient observations, their distinct isometric embeddings, and adjoint pullbacks. -/

@[expose] public section

noncomputable section

namespace GradientSelection.Pairwise

open scoped InnerProductSpace InnerProduct

variable {V H : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]
  [NormedAddCommGroup H] [InnerProductSpace ℝ H]

/-- One row of the model (g=p+Ex). The isometry uses the common latent coordinates. -/
structure AffineRow (V H : Type*) [NormedAddCommGroup V] [InnerProductSpace ℝ V]
    [NormedAddCommGroup H] [InnerProductSpace ℝ H] where
  visible : H
  embedding : V →ₗᵢ[ℝ] H
  orthogonal : ∀ x, ⟪visible, embedding x⟫_ℝ = 0

namespace AffineRow

def gradient (A : AffineRow V H) (x : V) : H := A.visible + A.embedding x

def normalizer (A : AffineRow V H) (x : V) : ℝ := √(‖A.visible‖ ^ 2 + ‖x‖ ^ 2)

theorem norm_gradient (A : AffineRow V H) (x : V) : ‖A.gradient x‖ = A.normalizer x := by
  have h : ‖A.gradient x‖ ^ 2 = ‖A.visible‖ ^ 2 + ‖x‖ ^ 2 := by
    simp only [gradient, norm_add_sq_real, A.orthogonal, mul_zero, add_zero, A.embedding.norm_map]
  rw [normalizer, ← h, Real.sqrt_sq (norm_nonneg _)]

theorem normalizer_pos (A : AffineRow V H) (hp : 0 < ‖A.visible‖) (x : V) :
    0 < A.normalizer x := Real.sqrt_pos.mpr (add_pos_of_pos_of_nonneg (sq_pos_of_pos hp) (sq_nonneg _))

variable [CompleteSpace V] [CompleteSpace H]

/-- The paper's (E^*m), taken separately for each embedding. -/
def pullback (A : AffineRow V H) (m : H) : V := A.embedding.toContinuousLinearMap.adjoint m

theorem inner_pullback (A : AffineRow V H) (m : H) (x : V) :
    ⟪x, A.pullback m⟫_ℝ = ⟪A.embedding x, m⟫_ℝ :=
  A.embedding.toContinuousLinearMap.adjoint_inner_right x m

theorem score_at_radius (A : AffineRow V H) (m : H) (hm : ‖m‖ = 1) (x y : V)
    (h : ‖y‖ = ‖x‖) :
    normalizedDot (A.gradient y) m =
      (⟪A.visible, m⟫_ℝ + ⟪y, A.pullback m⟫_ℝ) / A.normalizer x := by
  rw [normalizedDot, A.norm_gradient, hm, mul_one, gradient, inner_add_left, A.inner_pullback,
    normalizer, normalizer, h]

/-- Equal isometric embeddings give the same pullback, regardless of visible parts. -/
theorem pullback_eq_of_embedding_eq (A B : AffineRow V H) (h : A.embedding = B.embedding)
    (m : H) : A.pullback m = B.pullback m := by simp only [pullback, h]

end AffineRow

end GradientSelection.Pairwise

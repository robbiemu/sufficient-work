module

public import GradientSelection.Pairwise.Affine
public import Mathlib.Analysis.InnerProductSpace.PiL2

/-! Shared embeddings and the opposite-embedding regression from the manuscript review. -/

@[expose] public section

noncomputable section

namespace GradientSelection.Pairwise

open scoped InnerProductSpace

variable {V H : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]
  [NormedAddCommGroup H] [InnerProductSpace ℝ H]

/-- When the pullbacks coincide, the coefficient has rank at most one. -/
theorem rawSupport_shared_pullback (x y v : V) :
    rawSupport x y v v = ‖x - y‖ * ‖v‖ := by
  have hv : gramArea v v = 0 := by
    simp [gramArea, ← sq]
  have h : ‖x‖ ^ 2 * ‖v‖ ^ 2 + ‖y‖ ^ 2 * ‖v‖ ^ 2 - 2 * ⟪x, y⟫_ℝ * ‖v‖ ^ 2 =
      (‖x-y‖ * ‖v‖) ^ 2 := by rw [mul_pow, norm_sub_sq_real]; ring
  rw [rawSupport, hv, mul_zero, add_zero, real_inner_self_eq_norm_sq, h,
    Real.sqrt_sq (mul_nonneg (norm_nonneg _) (norm_nonneg _))]

/-- The residual term for a shared embedding is precisely the pullback norm times the
length of the normalized residual difference. -/
theorem correction_shared_pullback (x y v : V) {d e : ℝ} (hd : 0 < d) (he : 0 < e) :
    correction x y v v d e = ‖d⁻¹ • x - e⁻¹ • y‖ * ‖v‖ := by
  rw [← rawSupport_fixed_normalizers x y v v hd he, rawSupport_shared_pullback]

namespace AffineRow

/-- Reverse the coordinates of the latent embedding while keeping its image and visible part. -/
def opposite (A : AffineRow V H) : AffineRow V H where
  visible := A.visible
  embedding := A.embedding.comp (LinearIsometryEquiv.neg ℝ : V ≃ₗᵢ[ℝ] V).toLinearIsometry
  orthogonal x := A.orthogonal (-x)

theorem opposite_range (A : AffineRow V H) :
    Set.range A.opposite.embedding = Set.range A.embedding := by
  ext t
  constructor
  · rintro ⟨x, rfl⟩
    exact ⟨-x, rfl⟩
  · rintro ⟨x, rfl⟩
    exact ⟨-x, congrArg A.embedding (neg_neg x)⟩

theorem opposite_pullback [CompleteSpace V] [CompleteSpace H] (A : AffineRow V H) (m : H) :
    A.opposite.pullback m = -A.pullback m := by
  apply ext_inner_left ℝ
  intro x
  rw [A.opposite.inner_pullback, inner_neg_right, A.inner_pullback]
  change ⟪A.embedding (-x), m⟫_ℝ = _
  rw [map_neg, inner_neg_left]

end AffineRow

/-- An exact positive-visible-radius example in the plane: opposite coordinate embeddings of
the horizontal line have the same image but pullbacks (+1,-1). With identical latent rows
of length one the actual cosine gap is (2/\sqrt 2). -/
theorem opposite_embedding_regression :
    ∃ (A B : AffineRow ℝ (EuclideanSpace ℝ (Fin 2))) (m : EuclideanSpace ℝ (Fin 2)),
      ‖m‖ = 1 ∧ ‖A.visible‖ = 1 ∧ A.visible = B.visible ∧
      Set.range A.embedding = Set.range B.embedding ∧ A.pullback m = 1 ∧ B.pullback m = -1 ∧
      normalizedDot (A.gradient 1) m - normalizedDot (B.gradient 1) m = 2 / √2 := by
  let m : EuclideanSpace ℝ (Fin 2) := EuclideanSpace.single 0 1
  let p : EuclideanSpace ℝ (Fin 2) := EuclideanSpace.single 1 1
  have hm : ‖m‖ = 1 := by simp [m, EuclideanSpace.single]
  have hp : ‖p‖ = 1 := by simp [p, EuclideanSpace.single]
  have hpm : ⟪p, m⟫_ℝ = 0 := by
    simp [p, m, EuclideanSpace.inner_single_left]
  let E : ℝ →ₗᵢ[ℝ] EuclideanSpace ℝ (Fin 2) :=
    { toLinearMap := LinearMap.toSpanSingleton ℝ _ m
      norm_map' := fun t => by simp [norm_smul, hm] }
  let A : AffineRow ℝ (EuclideanSpace ℝ (Fin 2)) :=
    { visible := p, embedding := E, orthogonal := fun t => by
        change ⟪p, t • m⟫_ℝ = 0
        rw [real_inner_smul_right, hpm, mul_zero] }
  have ha : A.pullback m = 1 := by
    have ht := A.inner_pullback m 1
    change ⟪(1 : ℝ), A.pullback m⟫_ℝ = ⟪(1 : ℝ) • m, m⟫_ℝ at ht
    simpa [real_inner_self_eq_norm_sq, hm] using ht
  have hb := A.opposite_pullback m
  rw [ha] at hb
  refine ⟨A, A.opposite, m, hm, hp, rfl, A.opposite_range.symm, ha, hb, ?_⟩
  rw [A.score_at_radius m hm 1 1 rfl, A.opposite.score_at_radius m hm 1 1 rfl, ha, hb]
  change (⟪p, m⟫_ℝ + ⟪(1 : ℝ), 1⟫_ℝ) / √(‖p‖ ^ 2 + ‖(1 : ℝ)‖ ^ 2) -
    (⟪p, m⟫_ℝ + ⟪(1 : ℝ), -1⟫_ℝ) / √(‖p‖ ^ 2 + ‖(1 : ℝ)‖ ^ 2) = _
  rw [hpm, hp]
  norm_num
  field_simp
  nlinarith [Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 2)]

end GradientSelection.Pairwise

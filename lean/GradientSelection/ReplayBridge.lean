module

public import GradientSelection.ExactReplay
public import GradientSelection.Pairwise.SharedEmbedding
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.NormNum

/-! The executable's integer inputs are the coordinates of a pair of actual
affine-row gradients in the plane. -/

@[expose] public section

noncomputable section

namespace GradientSelection.ExactReplay

open GradientSelection.Pairwise
open scoped InnerProductSpace

abbrev Plane := EuclideanSpace ℝ (Fin 2)

def toPlane (z : Int × Int) : Plane := WithLp.toLp 2 ![(z.1 : ℝ), (z.2 : ℝ)]

theorem inner_toPlane (x y : Int × Int) : ⟪toPlane x, toPlane y⟫_ℝ = (dot x y : ℝ) := by
  simp [toPlane, EuclideanSpace.inner_toLp_toLp, dotProduct, Fin.sum_univ_two,
    dot, Int.cast_add, Int.cast_mul, mul_comm]

theorem normSq_toPlane (x : Int × Int) : ‖toPlane x‖^2 = (normSq x : ℝ) := by
  rw [← real_inner_self_eq_norm_sq, inner_toPlane]
  rfl

theorem cosine_toPlane (x y : Int × Int) : normalizedDot (toPlane x) (toPlane y) =
    (dot x y : ℝ) / √((normSq x * normSq y : ℤ) : ℝ) := by
  rw [normalizedDot, inner_toPlane, Int.cast_mul, ← normSq_toPlane x, ← normSq_toPlane y,
    ← mul_pow, Real.sqrt_sq (mul_nonneg (norm_nonneg _) (norm_nonneg _))]

theorem real_gap_from_replay (r : ℤ) (he : (normalizers r).1 = (normalizers r).2) :
    normalizedDot (toPlane (gradients r).1) (toPlane direction) -
      normalizedDot (toPlane (gradients r).2) (toPlane direction) =
      (gapNumerator r : ℝ) / √((normalizers r).1 : ℝ) := by
  rw [cosine_toPlane, cosine_toPlane]
  change _ / √((normalizers r).1 : ℝ) - _ / √((normalizers r).2 : ℝ) = _
  rw [← he, ← sub_div, ← Int.cast_sub]
  rfl

theorem opposite_fixture_cosine_gaps :
    normalizedDot (toPlane (gradients (-1)).1) (toPlane direction) -
        normalizedDot (toPlane (gradients (-1)).2) (toPlane direction) = -2 / √10 ∧
      normalizedDot (toPlane (gradients 1).1) (toPlane direction) -
        normalizedDot (toPlane (gradients 1).2) (toPlane direction) = 6 / √10 := by
  obtain ⟨hneg, hpos, hn, hp⟩ := reviewFixture
  constructor
  · rw [real_gap_from_replay (-1) (by rw [hn]), hneg, hn]
    norm_num
  · rw [real_gap_from_replay 1 (by rw [hp]), hpos, hp]
    norm_num

/-- The real rows have opposite embeddings of the same latent line, and the
full gradients agree coordinate by coordinate with the executable. -/
theorem opposite_fixture_affine_rows :
    ∃ A B : AffineRow ℝ Plane,
      Set.range A.embedding = Set.range B.embedding ∧
      B.pullback (toPlane direction) = - A.pullback (toPlane direction) ∧
      ∀ r : ℤ, A.gradient (r : ℝ) = toPlane (gradients r).1 ∧
        B.gradient (r : ℝ) = toPlane (gradients r).2 := by
  let u : Plane := EuclideanSpace.single 0 1
  let v : Plane := EuclideanSpace.single 1 1
  have hv : ‖v‖ = 1 := by simp [v, EuclideanSpace.single]
  have huv : ⟪u, v⟫_ℝ = 0 := by simp [u, v, EuclideanSpace.inner_single_left]
  let E : ℝ →ₗᵢ[ℝ] Plane :=
    { toLinearMap := LinearMap.toSpanSingleton ℝ _ v
      norm_map' := fun r ↦ by simp [norm_smul, hv] }
  let A : AffineRow ℝ Plane :=
    { visible := u, embedding := E, orthogonal := fun r ↦ by
        change ⟪u, r • v⟫_ℝ = 0
        rw [real_inner_smul_right, huv, mul_zero] }
  let B : AffineRow ℝ Plane :=
    { A.opposite with
      visible := -u
      orthogonal := fun r ↦ by
        change ⟪-u, (-r) • v⟫_ℝ = 0
        rw [real_inner_smul_right, inner_neg_left, huv, neg_zero, mul_zero] }
  refine ⟨A, B, A.opposite_range.symm, A.opposite_pullback _, fun r ↦ ⟨?_, ?_⟩⟩
  · ext j
    fin_cases j <;>
      norm_num [A, E, u, v, AffineRow.gradient, toPlane, gradients, EuclideanSpace.single]
  · ext j
    fin_cases j <;> norm_num [A, B, E, u, v, AffineRow.gradient, AffineRow.opposite,
      toPlane, gradients, EuclideanSpace.single]

end GradientSelection.ExactReplay

module

public import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Centering the rows of a page, and bounding centered weights from an interval box. -/

@[expose] public section

open scoped BigOperators

namespace KVReads.AttentionRefinement

variable {I D : Type*} [Fintype I]

/-- The arithmetic mean of the value residuals on one page. -/
noncomputable def pageMean (e : I → EuclideanSpace ℝ D) : EuclideanSpace ℝ D :=
  (Fintype.card I : ℝ)⁻¹ • ∑ i, e i

/-- The matrix whose rows are the value residuals minus their page mean. -/
noncomputable def centeredRows (e : I → EuclideanSpace ℝ D) : Matrix I D ℝ :=
  fun i j ↦ (e i - pageMean e) j

theorem sum_centeredRows [Nonempty I] (e : I → EuclideanSpace ℝ D) :
    ∑ i, (e i - pageMean e) = 0 := by
  have hn : (Fintype.card I : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr Fintype.card_ne_zero
  simp [Finset.sum_sub_distrib, pageMean, ← Nat.cast_smul_eq_nsmul ℝ, smul_smul, hn]

noncomputable def weightMean (w : I → ℝ) : ℝ := (∑ i, w i) / Fintype.card I

/-- Coordinates of the orthogonal projection onto the mean-zero weights. -/
noncomputable def centeredWeights (w : I → ℝ) : EuclideanSpace ℝ I :=
  WithLp.toLp 2 fun i ↦ w i - weightMean w

/-- Greatest possible distance to the scalar center in each interval. -/
noncomputable def endpointDistances (lo hi : I → ℝ) (t : ℝ) : EuclideanSpace ℝ I :=
  WithLp.toLp 2 fun i ↦ max (t - lo i) (hi i - t)

/-- The sum of the squared distances to any scalar center exceeds the sum about the mean
by the squared distance between the centers, counted once for each row. -/
theorem sum_sq_about_center [Nonempty I] (w : I → ℝ) (t : ℝ) :
    ∑ i, (w i - t)^2 =
      (∑ i, (w i - weightMean w)^2) + Fintype.card I * (weightMean w - t)^2 := by
  have hn : (Fintype.card I : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr Fintype.card_ne_zero
  have hz : ∑ i, (w i - weightMean w) = 0 := by
    simp [Finset.sum_sub_distrib, weightMean, nsmul_eq_mul, mul_div_cancel₀ _ hn]
  calc
    _ = ∑ i, ((w i - weightMean w)^2 + (2 * (weightMean w - t)) * (w i - weightMean w)
        + (weightMean w - t)^2) := Finset.sum_congr rfl fun _ _ ↦ by ring
    _ = _ := by simp [Finset.sum_add_distrib, ← Finset.mul_sum, hz, nsmul_eq_mul]

theorem centeredWeights_norm_le [Nonempty I] (w lo hi : I → ℝ) (t : ℝ)
    (hlo : ∀ i, lo i ≤ w i) (hhi : ∀ i, w i ≤ hi i) :
    ‖centeredWeights w‖ ≤ ‖endpointDistances lo hi t‖ := by
  apply (sq_le_sq₀ (norm_nonneg _) (norm_nonneg _)).mp
  rw [EuclideanSpace.real_norm_sq_eq, EuclideanSpace.real_norm_sq_eq]
  change (∑ i, (w i - weightMean w)^2) ≤ ∑ i, (max (t - lo i) (hi i - t))^2
  calc
    _ ≤ ∑ i, (w i - t)^2 := by
      rw [sum_sq_about_center w t]
      exact le_add_of_nonneg_right (mul_nonneg (Nat.cast_nonneg _) (sq_nonneg _))
    _ ≤ _ := Finset.sum_le_sum fun i _ ↦ by
      have hdist : |w i - t| ≤ max (t - lo i) (hi i - t) := by
        apply abs_le.mpr
        constructor
        · linarith [hlo i, le_max_left (t - lo i) (hi i - t)]
        · exact (sub_le_sub_right (hhi i) t).trans (le_max_right _ _)
      rw [← sq_abs (w i - t)]
      exact (sq_le_sq₀ (abs_nonneg _) ((abs_nonneg _).trans hdist)).2 hdist

end KVReads.AttentionRefinement

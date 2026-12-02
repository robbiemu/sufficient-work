module

public import KVReads.AttentionRefinement.Centering
public import Mathlib.Analysis.CStarAlgebra.Matrix
import Mathlib.Tactic.Abel

/-! The page residual proposition for an arbitrary visible representation and weight box. -/

@[expose] public section

open scoped BigOperators Matrix.Norms.L2Operator

namespace KVReads.AttentionRefinement

variable {I D : Type*} [Fintype I] [Fintype D]

/-- A sealed witness for the specific residuals `e i = v i - p i`. The matrix norm
here is the operator norm between the two Euclidean spaces. -/
structure PageWitness [DecidableEq D] (e : I → EuclideanSpace ℝ D) where
  meanCap : ℝ
  spectralCap : ℝ
  mean_le : ‖pageMean e‖ ≤ meanCap
  spectral_le : ‖centeredRows e‖ ≤ spectralCap

omit [Fintype D] in
theorem weightedResidual_decomposition [Nonempty I] (w : I → ℝ) (e : I → EuclideanSpace ℝ D) :
    (∑ i, w i • e i) = (∑ i, w i) • pageMean e +
      ∑ i, centeredWeights w i • (e i - pageMean e) := by
  have hcenter : (∑ i, centeredWeights w i • (e i - pageMean e)) =
      ∑ i, w i • (e i - pageMean e) := by
    change (∑ i, (w i - weightMean w) • (e i - pageMean e)) = _
    simp_rw [sub_smul]
    rw [Finset.sum_sub_distrib, ← Finset.smul_sum, sum_centeredRows, smul_zero, sub_zero]
  rw [hcenter]
  simp_rw [smul_sub, Finset.sum_sub_distrib, Finset.sum_smul]
  abel

/-- Multiplying the transposed centered matrix by page weights gives the centered
value contribution. The transpose has the same Euclidean operator norm. -/
theorem norm_centeredRows_sum_le [DecidableEq D] (e : I → EuclideanSpace ℝ D)
    (a : EuclideanSpace ℝ I) :
    ‖∑ i, a i • (e i - pageMean e)‖ ≤ ‖centeredRows e‖ * ‖a‖ := by
  classical
  have happly : (EuclideanSpace.equiv D ℝ).symm ((centeredRows e).conjTranspose.mulVec a) =
      ∑ i, a i • (e i - pageMean e) := by
    ext j
    simp [Matrix.mulVec, dotProduct, centeredRows, mul_comm]
  have hop := Matrix.l2_opNorm_mulVec (centeredRows e).conjTranspose a
  rw [happly, Matrix.l2_opNorm_conjTranspose] at hop
  exact hop

/-- First inequality of the page proposition, retaining the true centered weights. -/
theorem pageResidual_le_projected [Nonempty I] [DecidableEq D]
    (w hi : I → ℝ) (e : I → EuclideanSpace ℝ D) (W : PageWitness e)
    (hw : ∀ i, 0 ≤ w i) (hhi : ∀ i, w i ≤ hi i) :
    ‖∑ i, w i • e i‖ ≤ W.meanCap * (∑ i, hi i) + W.spectralCap * ‖centeredWeights w‖ := by
  have hmass : 0 ≤ ∑ i, w i := Finset.sum_nonneg fun i _ ↦ hw i
  have hmass_le : ∑ i, w i ≤ ∑ i, hi i := Finset.sum_le_sum fun i _ ↦ hhi i
  rw [weightedResidual_decomposition w e]
  refine (norm_add_le _ _).trans (add_le_add ?_ ?_)
  · rw [norm_smul, Real.norm_eq_abs, abs_of_nonneg hmass, mul_comm W.meanCap]
    exact mul_le_mul hmass_le W.mean_le (norm_nonneg _) (hmass.trans hmass_le)
  · exact (norm_centeredRows_sum_le e _).trans
      (mul_le_mul_of_nonneg_right W.spectral_le (norm_nonneg _))

/-- A page can use any scalar `t` to turn its key intervals into a computable
upper bound on the length of the centered weights. -/
theorem pageResidual_le_interval [Nonempty I] [DecidableEq D]
    (w lo hi : I → ℝ) (e : I → EuclideanSpace ℝ D) (W : PageWitness e) (t : ℝ)
    (hw : ∀ i, 0 ≤ w i) (hlo : ∀ i, lo i ≤ w i) (hhi : ∀ i, w i ≤ hi i) :
    ‖∑ i, w i • e i‖ ≤ W.meanCap * (∑ i, hi i) + W.spectralCap * ‖endpointDistances lo hi t‖ :=
  (pageResidual_le_projected w hi e W hw hhi).trans <| add_le_add le_rfl
    (mul_le_mul_of_nonneg_left (centeredWeights_norm_le w lo hi t hlo hhi)
      ((norm_nonneg _).trans W.spectral_le))

/-- Triangle bound from one certified residual radius per row. -/
theorem pageResidual_le_rows (w hi r : I → ℝ) (e : I → EuclideanSpace ℝ D)
    (hw : ∀ i, 0 ≤ w i) (hhi : ∀ i, w i ≤ hi i) (hr : ∀ i, ‖e i‖ ≤ r i) :
    ‖∑ i, w i • e i‖ ≤ ∑ i, hi i * r i := by
  refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun i _ ↦ ?_)
  rw [norm_smul, Real.norm_eq_abs, abs_of_nonneg (hw i)]
  exact mul_le_mul (hhi i) (hr i) (norm_nonneg _) ((hw i).trans (hhi i))

/-- Both bounds enclose the same page error, so the guard may sum their per-page minima. -/
theorem pageResidual_le_min [Nonempty I] [DecidableEq D]
    (w lo hi r : I → ℝ) (e : I → EuclideanSpace ℝ D) (W : PageWitness e) (t : ℝ)
    (hw : ∀ i, 0 ≤ w i) (hlo : ∀ i, lo i ≤ w i) (hhi : ∀ i, w i ≤ hi i)
    (hr : ∀ i, ‖e i‖ ≤ r i) : ‖∑ i, w i • e i‖ ≤
      min (W.meanCap * (∑ i, hi i) + W.spectralCap * ‖endpointDistances lo hi t‖)
          (∑ i, hi i * r i) :=
  le_min (pageResidual_le_interval w lo hi e W t hw hlo hhi) (pageResidual_le_rows w hi r e hw hhi hr)

end KVReads.AttentionRefinement

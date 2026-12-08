module

public import KVReads.AttentionRefinement.SpectralEnclosure
public import Mathlib.Analysis.CStarAlgebra.Matrix

/-! The writer's spectral-norm bound for the true centered residual matrix, enclosed
through the Gram row sums of its computed approximation and the entrywise errors. -/

@[expose] public section

open Matrix KVReads.AttentionRefinement
open scoped BigOperators Matrix.Norms.L2Operator

namespace KVReads.RollingValue

variable {I J : Type*} [Fintype I] [Fintype J] [DecidableEq J]

private theorem opNorm_le_sqrt_of_action (A : Matrix I J ℝ) {L : ℝ} (hL : 0 ≤ L)
    (ha : ∀ x : J → ℝ, ∑ i, ((A *ᵥ x) i) ^ 2 ≤ L * ∑ j, (x j) ^ 2) :
    ‖A‖ ≤ Real.sqrt L := by
  rw [Matrix.l2_opNorm_def]
  apply ContinuousLinearMap.opNorm_le_bound _ (Real.sqrt_nonneg _)
  intro x
  change ‖(EuclideanSpace.equiv I ℝ).symm (A *ᵥ x)‖ ≤ Real.sqrt L * ‖x‖
  apply (sq_le_sq₀ (norm_nonneg _) (mul_nonneg (Real.sqrt_nonneg _) (norm_nonneg _))).mp
  rw [mul_pow, Real.sq_sqrt hL, EuclideanSpace.real_norm_sq_eq, EuclideanSpace.real_norm_sq_eq]
  exact ha x

/-- The row sums of the computed Gram bound every squared directional stretch,
and their square root bounds the Euclidean operator norm of the computed matrix. -/
theorem opNorm_le_sqrt_gramRowSums (A : Matrix I J ℝ) {L : ℝ} (hL : 0 ≤ L)
    (hrows : ∀ j, ∑ k, |(Aᵀ * A) j k| ≤ L) : ‖A‖ ≤ Real.sqrt L := by
  have herm : (Aᵀ * A).IsHermitian := by
    simpa only [Matrix.conjTranspose_eq_transpose_of_trivial] using isHermitian_conjTranspose_mul_self A
  apply opNorm_le_sqrt_of_action A hL
  intro x
  have h := rayleighUpper_of_rowSums herm hrows x
  rw [← Matrix.mulVec_mulVec, Matrix.dotProduct_mulVec, Matrix.vecMul_transpose] at h
  simpa only [dotProduct, sq] using h

/-- Rowwise Cauchy–Schwarz turns the entrywise error box into a Frobenius bound
on the Euclidean operator norm. The two matrix dimensions may differ. -/
theorem opNorm_le_frobeniusBox (M D : Matrix I J ℝ) (hentry : ∀ i j, |M i j| ≤ D i j) :
    ‖M‖ ≤ Real.sqrt (∑ i, ∑ j, D i j ^ 2) := by
  apply opNorm_le_sqrt_of_action M (Finset.sum_nonneg fun i _ ↦ Finset.sum_nonneg fun j _ ↦ sq_nonneg _)
  intro x
  rw [Finset.sum_mul]
  refine Finset.sum_le_sum fun i _ ↦ ?_
  have hcs := Finset.sum_mul_sq_le_sq_mul_sq Finset.univ (M i) x
  refine hcs.trans (mul_le_mul_of_nonneg_right (Finset.sum_le_sum fun j _ ↦ ?_)
    (Finset.sum_nonneg fun j _ ↦ sq_nonneg (x j)))
  exact (sq_abs (M i j)).symm.le.trans
    ((sq_le_sq₀ (abs_nonneg _) ((abs_nonneg _).trans (hentry i j))).2 (hentry i j))

/-- Lemma 3. The writer may use any upper bounds on the absolute entries of
the approximate Gram. Its largest retained row sum is a valid choice of `L`. -/
theorem spectralRadius_of_gramRowCaps (C A D : Matrix I J ℝ) (g : Matrix J J ℝ)
    {L : ℝ} (hL : 0 ≤ L) (hentry : ∀ i j, |C i j - A i j| ≤ D i j)
    (hgram : ∀ j k, |(Aᵀ * A) j k| ≤ g j k) (hrows : ∀ j, ∑ k, g j k ≤ L) :
    ‖C‖ ≤ Real.sqrt L + Real.sqrt (∑ i, ∑ j, D i j ^ 2) := by
  have hA := opNorm_le_sqrt_gramRowSums A hL (fun j ↦
    (Finset.sum_le_sum fun k _ ↦ hgram j k).trans (hrows j))
  have herr := opNorm_le_frobeniusBox (C - A) D hentry
  calc
    ‖C‖ = ‖A + (C - A)‖ := by rw [add_comm A, sub_add_cancel]
    _ ≤ ‖A‖ + ‖C - A‖ := norm_add_le _ _
    _ ≤ _ := add_le_add hA herr

end KVReads.RollingValue

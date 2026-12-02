module

public import KVReads.AttentionRefinement.SpectralGram
import Mathlib.LinearAlgebra.Matrix.Gershgorin
import Mathlib.Tactic.Linarith

/-! One-sided certification of a spectral shift using a symmetric estimate,
entrywise error allowances, and absolute row sums of the factor residual. -/

@[expose] public section

open Matrix
open scoped BigOperators

namespace KVReads.AttentionRefinement

variable {D : Type*} [Fintype D] [DecidableEq D]

/-- Residual of a supplied candidate factor. No triangularity, exact factorization,
or positivity of the shifted estimate is required. -/
def gramDefect {K : Type*} [Ring K] (estimate L : Matrix D D K) (α : K) : Matrix D D K :=
  α • 1 - estimate - L * Lᵀ

/-- The maximum absolute row sum of a nonempty square matrix. -/
def maxAbsRowSum {K : Type*} [Ring K] [LinearOrder K] [Nonempty D] (A : Matrix D D K) : K :=
  Finset.univ.sup' Finset.univ_nonempty fun j ↦ ∑ k, |A j k|

/-- Gershgorin bounds every eigenvalue of a real symmetric matrix by any upper
bound on its absolute row sums. This also bounds all its Rayleigh quotients. -/
theorem rayleighUpper_of_rowSums {A : Matrix D D ℝ} (hA : A.IsHermitian) {r : ℝ}
    (hrows : ∀ j, ∑ k, |A j k| ≤ r) : RayleighUpper A r := by
  apply (rayleighUpper_iff_eigenvalues_le hA r).2
  intro i
  have hμ : Module.End.HasEigenvalue A.toLin' (hA.eigenvalues i) := by
    rw [Module.End.hasEigenvalue_iff_mem_spectrum, Matrix.spectrum_toLin']
    exact hA.eigenvalues_mem_spectrum_real i
  obtain ⟨j, hj⟩ := eigenvalue_mem_ball hμ
  rw [Metric.mem_closedBall, Real.dist_eq, Finset.sum_erase_eq_sub (Finset.mem_univ j)] at hj
  simp only [Real.norm_eq_abs] at hj
  linarith [le_abs_self (hA.eigenvalues i - A j j), le_abs_self (A j j), hrows j]

/-- A certified absolute value cap for each entry of the estimation error
contributes at most the width times that cap to a Rayleigh quotient. -/
theorem rayleighUpper_of_entryError {G estimate : Matrix D D ℝ}
    (hG : G.IsHermitian) (hestimate : estimate.IsHermitian) {η : ℝ}
    (hentry : ∀ j k, |G j k - estimate j k| ≤ η) :
    RayleighUpper (G - estimate) (Fintype.card D * η) := by
  apply rayleighUpper_of_rowSums (hG.sub hestimate)
  intro j
  simpa [nsmul_eq_mul] using Finset.sum_le_sum (s := Finset.univ) (fun k _ ↦ hentry j k)

/-- Adding the two directional errors and discarding the nonnegative quadratic
form of `L * Lᵀ` yields the Appendix A eigenvalue cap in every direction. -/
theorem rayleighUpper_of_gramDefect {G estimate : Matrix D D ℝ} (L : Matrix D D ℝ)
    (hG : G.IsHermitian) (hestimate : estimate.IsHermitian) (α η rowCap : ℝ)
    (hentry : ∀ j k, |G j k - estimate j k| ≤ η)
    (hrows : ∀ j, ∑ k, |gramDefect estimate L α j k| ≤ rowCap) :
    RayleighUpper G (α + rowCap + Fintype.card D * η) := by
  have hfactor : (L * Lᵀ).PosSemidef := by
    simpa only [Matrix.conjTranspose_eq_transpose_of_trivial] using posSemidef_self_mul_conjTranspose L
  have hs : (gramDefect estimate L α).IsHermitian :=
    ((Matrix.isHermitian_one.smul (show IsSelfAdjoint α by simp [IsSelfAdjoint])).sub hestimate).sub
      hfactor.isHermitian
  have hdefect : RayleighUpper (-(gramDefect estimate L α)) rowCap :=
    rayleighUpper_of_rowSums hs.neg (by simpa using hrows)
  intro u
  have h₁ := rayleighUpper_of_entryError hG hestimate hentry u
  have h₂ := hdefect u
  have h₃ := hfactor.dotProduct_mulVec_nonneg u
  simp only [gramDefect, neg_mulVec, dotProduct_neg, sub_mulVec, dotProduct_sub,
    smul_mulVec, one_mulVec, dotProduct_smul, smul_eq_mul] at h₁ h₂
  simp only [star_trivial] at h₃
  linarith only [h₁, h₂, h₃]

/-- The manuscript shift enclosure with its exact maximum absolute residual row sum. -/
theorem largestEigenvalue_le_gramDefect [Nonempty D] {G estimate : Matrix D D ℝ}
    (L : Matrix D D ℝ) (hG : G.IsHermitian) (hestimate : estimate.IsHermitian)
    (α η : ℝ) (hentry : ∀ j k, |G j k - estimate j k| ≤ η) :
    largestEigenvalue hG ≤ α + maxAbsRowSum (gramDefect estimate L α) + Fintype.card D * η :=
  (rayleighUpper_iff_largestEigenvalue_le hG _).1
    (rayleighUpper_of_gramDefect L hG hestimate α η _ hentry
      (fun j ↦ Finset.le_sup' (fun b ↦ ∑ k, |gramDefect estimate L α b k|) (Finset.mem_univ j)))

end KVReads.AttentionRefinement

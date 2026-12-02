module

public import Mathlib.Analysis.Matrix.Order
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! The weighted Gram matrix for visible key uncertainty, and its Euclidean
numerator bound. The row index may be empty and each radius may vanish. -/

@[expose] public section

open Matrix
open scoped BigOperators InnerProductSpace

namespace KVReads.AttentionRefinement

variable {T D : Type*} [Fintype T]

/-- The matrix with entries `∑ i, ρ i * d i j * d i k`. The same definition
computes over the rationals and models real centered representatives. -/
def weightedGram {K : Type*} [CommSemiring K] (ρ : T → K) (d : T → D → K) :
    Matrix D D K :=
  ∑ i, ρ i • vecMulVec (d i) (d i)

theorem weightedGram_apply {K : Type*} [CommSemiring K] (ρ : T → K) (d : T → D → K)
    (j k : D) : weightedGram ρ d j k = ∑ i, ρ i * (d i j * d i k) := by
  simp [weightedGram, Matrix.sum_apply, vecMulVec_apply]

theorem weightedGram_isHermitian (ρ : T → ℝ) (d : T → D → ℝ) :
    (weightedGram ρ d).IsHermitian := by
  apply Matrix.IsHermitian.ext
  intro j k
  simp [weightedGram_apply, mul_comm (d _ k) (d _ j)]

variable [Fintype D]

/-- The quadratic form of the Gram is a sum of squared directional projections. -/
theorem weightedGram_quadratic (ρ : T → ℝ) (d : T → D → ℝ) (u : D → ℝ) :
    u ⬝ᵥ (weightedGram ρ d *ᵥ u) = ∑ i, ρ i * (u ⬝ᵥ d i) ^ 2 := by
  simp only [weightedGram, Matrix.sum_mulVec, dotProduct_sum, smul_mulVec, dotProduct_smul,
    smul_eq_mul, dotProduct_mulVec, vecMul_vecMulVec, smul_dotProduct, sq]
  exact Finset.sum_congr rfl fun i _ ↦ by rw [dotProduct_comm (d i) u]

/-- All directional energies are at most the cap times the squared length.
This homogeneous Rayleigh bound includes the zero direction. -/
def RayleighUpper (G : Matrix D D ℝ) (cap : ℝ) : Prop :=
  ∀ u : D → ℝ, u ⬝ᵥ (G *ᵥ u) ≤ cap * (u ⬝ᵥ u)

/-- The largest eigenvalue among Mathlib's real eigenvalues of a symmetric matrix. -/
noncomputable def largestEigenvalue [DecidableEq D] [Nonempty D]
    {G : Matrix D D ℝ} (hG : G.IsHermitian) : ℝ :=
  Finset.univ.sup' Finset.univ_nonempty hG.eigenvalues

open scoped MatrixOrder Matrix.Norms.L2Operator in
theorem rayleighUpper_iff_eigenvalues_le [DecidableEq D] {G : Matrix D D ℝ}
    (hG : G.IsHermitian) (cap : ℝ) : RayleighUpper G cap ↔ ∀ i, hG.eigenvalues i ≤ cap := by
  have hshift : (cap • (1 : Matrix D D ℝ) - G).IsHermitian :=
    (Matrix.isHermitian_one.smul (show IsSelfAdjoint cap by simp [IsSelfAdjoint])).sub hG
  have horder : RayleighUpper G cap ↔ G ≤ algebraMap ℝ (Matrix D D ℝ) cap := by
    rw [Matrix.le_iff, Algebra.algebraMap_eq_smul_one, Matrix.posSemidef_iff_dotProduct_mulVec]
    rw [and_iff_right hshift]
    simp [RayleighUpper, sub_mulVec, smul_mulVec, dotProduct_sub, dotProduct_smul]
  rw [horder, le_algebraMap_iff_spectrum_le (hG : IsSelfAdjoint G), hG.spectrum_real_eq_range_eigenvalues]
  simp

theorem rayleighUpper_iff_largestEigenvalue_le [DecidableEq D] [Nonempty D]
    {G : Matrix D D ℝ} (hG : G.IsHermitian) (cap : ℝ) :
    RayleighUpper G cap ↔ largestEigenvalue hG ≤ cap := by
  rw [rayleighUpper_iff_eigenvalues_le hG, largestEigenvalue, Finset.sup'_le_iff]
  simp

/-- Weighted Cauchy–Schwarz, with no division by row radii. -/
theorem directional_key_sq_le (δ ρ projection : T → ℝ) (hδ : ∀ i, |δ i| ≤ ρ i) :
    (∑ i, δ i * projection i) ^ 2 ≤ (∑ i, ρ i) * ∑ i, ρ i * (projection i) ^ 2 := by
  have hρ (i : T) : 0 ≤ ρ i := (abs_nonneg _).trans (hδ i)
  apply Finset.sum_sq_le_sum_mul_sum_of_sq_le_mul _ (fun i _ ↦ hρ i)
    (fun i _ ↦ mul_nonneg (hρ i) (sq_nonneg (projection i)))
  intro i _
  have hi : (δ i) ^ 2 ≤ (ρ i) ^ 2 := by
    simpa only [sq_abs] using (sq_le_sq₀ (abs_nonneg _) (hρ i)).2 (hδ i)
  simpa only [mul_pow, sq (ρ i), mul_assoc] using
    mul_le_mul_of_nonneg_right hi (sq_nonneg (projection i))

/-- The squared weighted directional bound is applied in the direction of the
numerator itself. The zero numerator is discharged before cancelling its norm. -/
theorem norm_weighted_key_le_of_rayleigh (δ ρ : T → ℝ) (d : T → EuclideanSpace ℝ D)
    (hδ : ∀ i, |δ i| ≤ ρ i) {cap : ℝ}
    (hcap : RayleighUpper (weightedGram ρ fun i ↦ ⇑(d i)) cap) :
    ‖∑ i, δ i • d i‖ ≤ Real.sqrt ((∑ i, ρ i) * cap) := by
  let y := ∑ i, δ i • d i
  change ‖y‖ ≤ _
  by_cases hy : y = 0
  · simp [hy]
  have hpos : 0 < ‖y‖ ^ 2 := sq_pos_of_pos (norm_pos_iff.mpr hy)
  have hself : (⇑y ⬝ᵥ ⇑y) = ‖y‖ ^ 2 := by
    simpa only [EuclideanSpace.inner_eq_star_dotProduct, star_trivial] using real_inner_self_eq_norm_sq y
  have hproj : (∑ i, δ i * (⇑y ⬝ᵥ ⇑(d i))) = ‖y‖ ^ 2 := by
    calc
      _ = ⟪∑ i, δ i • d i, y⟫_ℝ := by
        simp [sum_inner, EuclideanSpace.inner_eq_star_dotProduct]
      _ = _ := real_inner_self_eq_norm_sq y
  have hcs := directional_key_sq_le δ ρ (fun i ↦ ⇑y ⬝ᵥ ⇑(d i)) hδ
  rw [hproj, ← weightedGram_quadratic] at hcs
  have hray := hcap (⇑y)
  rw [hself] at hray
  have hR : 0 ≤ ∑ i, ρ i := Finset.sum_nonneg fun i _ ↦ (abs_nonneg _).trans (hδ i)
  apply Real.le_sqrt_of_sq_le
  apply le_of_mul_le_mul_right _ hpos
  calc
    ‖y‖ ^ 2 * ‖y‖ ^ 2 = (‖y‖ ^ 2) ^ 2 := (sq _).symm
    _ ≤ _ := hcs
    _ ≤ _ := mul_le_mul_of_nonneg_left hray hR
    _ = _ := (mul_assoc _ _ _).symm

/-- Appendix A's `sqrt (R * λmax(G))` numerator bound. Only the coordinate
index needs an inhabitant for its largest eigenvalue to exist. -/
theorem norm_weighted_key_le_largestEigenvalue [DecidableEq D] [Nonempty D]
    (δ ρ : T → ℝ) (d : T → EuclideanSpace ℝ D) (hδ : ∀ i, |δ i| ≤ ρ i) :
    ‖∑ i, δ i • d i‖ ≤ Real.sqrt ((∑ i, ρ i) *
      largestEigenvalue (weightedGram_isHermitian ρ fun i ↦ ⇑(d i))) :=
  norm_weighted_key_le_of_rayleigh δ ρ d hδ
    ((rayleighUpper_iff_largestEigenvalue_le _ _).2 le_rfl)

end KVReads.AttentionRefinement

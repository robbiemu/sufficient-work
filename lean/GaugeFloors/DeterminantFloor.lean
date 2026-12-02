module

public import FixedGridQuantization.Determinant
public import Mathlib.Analysis.CStarAlgebra.Matrix
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! The determinant floor under free outer axes, with the leading operator norm. -/

@[expose] public section

open scoped BigOperators InnerProductSpace

namespace GaugeFloors

open FixedGridQuantization

variable {n : Type*} [Fintype n] [DecidableEq n] [Nonempty n]

theorem averageRowSum_le_operatorNorm (T : Matrix n n ℝ) :
    averageRowSum T ≤ ‖(Matrix.toEuclideanCLM (n := n) (𝕜 := ℝ)) T‖ := by
  let k : ℝ := Fintype.card n
  have hk : 0 < k := by dsimp [k]; exact_mod_cast Fintype.card_pos
  let x : n → ℝ := fun _ ↦ 1 / √k
  let e : EuclideanSpace ℝ n := WithLp.toLp 2 x
  have he : ‖e‖ = 1 := by
    apply (sq_eq_sq₀ (norm_nonneg _) zero_le_one).mp
    rw [EuclideanSpace.real_norm_sq_eq]
    change (∑ _ : n, (1 / √k) ^ 2) = (1 : ℝ) ^ 2
    simp only [div_pow, one_pow, Real.sq_sqrt hk.le, Finset.sum_const, Finset.card_univ,
      nsmul_eq_mul]
    exact mul_div_cancel₀ _ hk.ne'
  have hdot : ⟪e, (Matrix.toEuclideanCLM (n := n) (𝕜 := ℝ)) T e⟫_ℝ = averageRowSum T := by
    change ⟪WithLp.toLp 2 x, (Matrix.toEuclideanCLM (n := n) (𝕜 := ℝ)) T (WithLp.toLp 2 x)⟫_ℝ = _
    rw [Matrix.toEuclideanCLM_toLp, EuclideanSpace.inner_toLp_toLp]
    unfold averageRowSum
    change (∑ i, (∑ j, T i j * (1 / √k)) * (1 / √k)) = (∑ i, ∑ j, T i j) / k
    simp_rw [← Finset.sum_mul, mul_assoc, div_eq_mul_inv, one_mul]
    rw [← mul_inv_rev, Real.mul_self_sqrt hk.le]
  calc
    _ = ⟪e, (Matrix.toEuclideanCLM (n := n) (𝕜 := ℝ)) T e⟫_ℝ := hdot.symm
    _ ≤ ‖e‖ * ‖(Matrix.toEuclideanCLM (n := n) (𝕜 := ℝ)) T e‖ := real_inner_le_norm _ _
    _ ≤ _ := by simpa only [he, one_mul, mul_one] using ((Matrix.toEuclideanCLM (n := n) (𝕜 := ℝ)) T).le_opNorm e

/-- Each positive factorization, under any supplied axes, satisfies both determinant bounds. -/
theorem determinantChannelFloor (X Y : Matrix n n ℝ) (hX : Above X 0) (hY : Above Y 0)
    {t : ℝ} (ht : 0 ≤ t) (hfloor : ∀ i j l, t ≤ X i j * Y j l) :
    let k : ℝ := Fintype.card n
    let T := X * Y
    let s := averageRowSum T
    let m := ‖(Matrix.toEuclideanCLM (n := n) (𝕜 := ℝ)) T‖
    |T.det| ≤ s * (√s - k * √t) ^ (2 * (Fintype.card n - 1)) ∧
      s * (√s - k * √t) ^ (2 * (Fintype.card n - 1)) ≤
        m * (√m - k * √t) ^ (2 * (Fintype.card n - 1)) := by
  obtain ⟨hcap, hdet⟩ := positiveFactors_det_bound X Y hX hY ht hfloor
  dsimp only at hcap hdet ⊢
  refine ⟨hdet, ?_⟩
  have hsm := averageRowSum_le_operatorNorm (X * Y)
  have hgap := sub_nonneg.mpr hcap
  exact mul_le_mul hsm
    (pow_le_pow_left₀ hgap (sub_le_sub_right (Real.sqrt_le_sqrt hsm) _) _)
    (pow_nonneg hgap _) (norm_nonneg _)

end GaugeFloors

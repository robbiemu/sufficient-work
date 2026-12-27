module

public import SharedAxes.Gap.Commutator
public import SharedAxes.Gap.OffDiagonal
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! The extra √2 on a skew matrix. An elementary two-vector calculation gives
the required singular-value bound directly over the reals. -/

@[expose] public section

noncomputable section

namespace SharedAxes.Gap

open Matrix Finset

variable {m n k : ℕ}

def frobenius (M : Matrix (Fin m) (Fin n) ℝ) := Real.sqrt (pairing M M)

theorem frobenius_nn (M : Matrix (Fin m) (Fin n) ℝ) : 0 ≤ frobenius M := Real.sqrt_nonneg _

theorem pairing_nn (M : Matrix (Fin m) (Fin n) ℝ) : 0 ≤ pairing M M :=
  sum_nonneg fun _ _ ↦ sum_nonneg fun _ _ ↦ mul_self_nonneg _

theorem frobenius_sq (M : Matrix (Fin m) (Fin n) ℝ) : frobenius M ^ 2 = pairing M M :=
  Real.sq_sqrt (pairing_nn _)

theorem pairing_cauchy (M T : Matrix (Fin m) (Fin n) ℝ) :
    pairing M T ^ 2 ≤ pairing M M * pairing T T := by
  simpa only [Fintype.sum_prod_type,sq,pairing] using
    sum_mul_sq_le_sq_mul_sq univ (fun p : Fin m × Fin n ↦ M p.1 p.2) (fun p ↦ T p.1 p.2)

private theorem pairing_outer (M : Matrix (Fin m) (Fin m) ℝ) (x y : Fin m → ℝ) :
    pairing M (vecMulVec y x) = (M *ᵥ x) ⬝ᵥ y := by
  simp only [pairing,vecMulVec_apply,dotProduct,mulVec,Finset.sum_mul]
  exact sum_congr rfl fun _ _ ↦ sum_congr rfl fun _ _ ↦ by ring

private theorem outer_sq (x y : Fin m → ℝ) :
    pairing (vecMulVec y x - vecMulVec x y) (vecMulVec y x - vecMulVec x y) =
      2 * (energy y * energy x - (x ⬝ᵥ y)^2) := by
  simp only [pairing,Matrix.sub_apply,vecMulVec_apply,energy,dotProduct]
  have h (i j) : (y i * x j - x i * y j) * (y i * x j - x i * y j) =
      y i^2*x j^2 + x i^2*y j^2 - 2*((x i*y i)*(x j*y j)) := by ring
  simp only [h,sum_add_distrib,sum_sub_distrib,← Finset.mul_sum,← Finset.sum_mul]
  ring

private theorem skew_vector {M : Matrix (Fin m) (Fin m) ℝ} (skew : Mᵀ = -M) (x : Fin m → ℝ) :
    2 * energy (M *ᵥ x) ≤ pairing M M * energy x := by
  let y := M *ᵥ x
  let W := vecMulVec y x - vecMulVec x y
  have hw : pairing M W = 2*energy y := by
    have he : pairing M W = pairing M (vecMulVec y x) - pairing M (vecMulVec x y) := by
      simp only [W,pairing,Matrix.sub_apply,mul_sub,sum_sub_distrib]
    have ht : (M *ᵥ y) ⬝ᵥ x = -(y ⬝ᵥ y) := by
      rw [dotProduct_comm,← dotProduct_transpose_mulVec,skew,Matrix.neg_mulVec,dotProduct_neg]
    rw [he,pairing_outer,pairing_outer,ht]
    change y ⬝ᵥ y - -(y ⬝ᵥ y) = _
    rw [dot_energy]
    ring
  by_cases hz : energy y = 0
  · change 2 * energy y ≤ _
    rw [hz,mul_zero]
    exact mul_nonneg (pairing_nn _) (energy_nn _)
  have hp := (energy_nn _).lt_of_ne (Ne.symm hz)
  have b := pairing_cauchy M W
  rw [hw,show pairing W W = _ from outer_sq x y] at b
  apply le_of_mul_le_mul_right _ hp
  change 2 * energy y * energy y ≤ _
  nlinarith only [b,mul_nonneg (pairing_nn M) (sq_nonneg (x ⬝ᵥ y))]

private theorem skew_op {M : Matrix (Fin m) (Fin m) ℝ} (skew : Mᵀ = -M) :
    op M ≤ frobenius M / Real.sqrt 2 := by
  have h : 0 < Real.sqrt 2 := by positivity
  have h' := div_nonneg (frobenius_nn M) h.le
  refine (op_le h' M).mpr fun x ↦ ?_
  apply le_of_sq_le_sq _ (mul_nonneg h' (len_nn _))
  rw [len_sq,mul_pow,div_pow,Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 2),frobenius_sq,len_sq]
  linarith only [skew_vector skew x]

theorem skew_nuclear {M : Matrix (Fin m) (Fin m) ℝ} (skew : Mᵀ = -M) :
    Real.sqrt 2 * frobenius M ≤ nuclearNorm M := by
  rcases (frobenius_nn M).eq_or_lt with h|h
  · rw [← h,mul_zero]
    exact nuclear_nonneg _
  have h₀ := (pairing_op M M).trans (mul_le_mul_of_nonneg_right (skew_op skew) (nuclear_nonneg M))
  rw [← frobenius_sq,div_mul_eq_mul_div,le_div_iff₀ (by positivity : 0 < Real.sqrt 2)] at h₀
  apply le_of_mul_le_mul_left _ h
  linarith only [h₀]

theorem skew_price (C : Matrix (Fin m) (Fin n) ℝ) (D : Matrix (Fin m) (Fin k) ℝ) :
    (2 - Real.sqrt 2) * frobenius (bracket (gram C) (gram D)) ≤
      beta * nuclearNorm (bracket (gram C) (gram D)) := by
  have skew : (bracket (gram C) (gram D))ᵀ = - bracket (gram C) (gram D) := by
    simp only [bracket,gram,transpose_sub,transpose_mul,transpose_transpose,neg_sub]
  refine le_trans ?_ (mul_le_mul_of_nonneg_left (skew_nuclear skew) beta_pos.le)
  rw [← mul_assoc]
  have eq : beta * Real.sqrt 2 = 2 - Real.sqrt 2 := by
    rw [beta,sub_mul,← sq,Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 2),one_mul]
  rw [eq]

end SharedAxes.Gap

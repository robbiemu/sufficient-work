module

public import SharedAxes.Endpoint.Projectors
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! The eigenspace projectors commute with every map commuting with the Gram.
In any diagonalizing basis they are exactly the corresponding row selectors. -/

@[expose] public section

noncomputable section

namespace SharedAxes.Endpoint

open Matrix Finset

variable {m n k : ℕ}

private theorem cut_intertwine {d : Fin m → ℝ} {e : Fin n → ℝ} {M : Matrix (Fin m) (Fin n) ℝ}
    (h : diagonal d * M = M * diagonal e) (r : ℝ) : cut d r * M = M * cut e r := by
  ext i j
  have he := congrFun (congrFun h i) j
  rw [diagonal_mul,mul_diagonal,mul_comm (M i j)] at he
  rw [cut,cut,diagonal_mul,mul_diagonal]
  by_cases hz : M i j = 0
  · simp [hz]
  · rw [mul_right_cancel₀ hz he,mul_comm]

variable {D : Matrix (Fin m) (Fin n) ℝ}

theorem preserve {E : Matrix (Fin m) (Fin m) ℝ} (h : Commute E (gram D)) (j : Block D) :
    Commute E (proj D j) := by
  have hc := congrArg (inBasis (origin D)) h.symm.eq
  rw [inBasis_mul,inBasis_mul,diagonalized] at hc
  apply inBasis_injective (origin D)
  rw [inBasis_mul,inBasis_mul,at_origin]
  exact (cut_intertwine hc _).symm

private theorem to_diag (P : Axes m) (H : Matrix (Fin m) (Fin m) ℝ) :
    inBasis P H * P.valᵀ = P.valᵀ * H := by
  simp only [inBasis,Matrix.mul_assoc,axes_mul_transpose,Matrix.mul_one]

private theorem from_diag (P : Axes m) (H : Matrix (Fin m) (Fin m) ℝ) :
    P.val * inBasis P H = H * P.val := by
  simp only [inBasis,← Matrix.mul_assoc,axes_mul_transpose,Matrix.one_mul]

theorem coordinate_cut (P : Axes m) (h : (inBasis P (gram D)).IsDiag) (j : Block D) :
    inBasis P (proj D j) = cut (diag (inBasis P (gram D))) j.val := by
  let W := P.valᵀ * (origin D).val
  have eq : diagonal (diag (inBasis P (gram D))) * W =
      W * diagonal (gram_hermitian D).eigenvalues := by
    rw [h.diagonal_diag, ← diagonalized]
    unfold W
    rw [← Matrix.mul_assoc,to_diag,Matrix.mul_assoc P.valᵀ _ (inBasis _ _),from_diag,Matrix.mul_assoc]
  have he := cut_intertwine eq j.val
  calc
    _ = W * cut (gram_hermitian D).eigenvalues j.val * Wᵀ := by
      simp only [W,inBasis,proj,fromAxes,transpose_mul,transpose_transpose,Matrix.mul_assoc]
    _ = _ := by
      rw [← he,Matrix.mul_assoc]
      simp only [W,transpose_mul,transpose_transpose,Matrix.mul_assoc,
        ← Matrix.mul_assoc (origin D).val (origin D).valᵀ, axes_mul_transpose,
        Matrix.one_mul,axes_transpose_mul,Matrix.mul_one]

theorem projected_rows (P : Axes m) (C : Matrix (Fin m) (Fin k) ℝ) (Q : Axes k)
    (h : (inBasis P (gram D)).IsDiag) (j : Block D) (i : Fin m) (a : Fin k) :
    inAxes P (proj D j * C) Q i a =
      if inBasis P (gram D) i i = j.val then inAxes P C Q i a else 0 := by
  have he : inAxes P (proj D j * C) Q = inBasis P (proj D j) * inAxes P C Q := by
    simp only [inAxes,inBasis,Matrix.mul_assoc,← Matrix.mul_assoc P.val P.valᵀ,
      axes_mul_transpose,Matrix.one_mul]
  rw [he,coordinate_cut P h,cut,diagonal_mul,diag_apply]
  split <;> simp

end SharedAxes.Endpoint

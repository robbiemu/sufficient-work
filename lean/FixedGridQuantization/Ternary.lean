module

public import Mathlib.LinearAlgebra.Matrix.NonsingularInverse
public import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity

@[expose] public section

namespace FixedGridQuantization

/-- Unit ternary rounding. Both boundary ties go to zero. -/
noncomputable def ternary (x : ℝ) : ℝ :=
  if x < -(1 / 2 : ℝ) then -1 else if 1 / 2 < x then 1 else 0

theorem ternary_eq_one_iff (x : ℝ) : ternary x = 1 ↔ 1 / 2 < x := by
  unfold ternary
  split_ifs with h₁ h₂ <;> norm_num <;> linarith

theorem ternary_eq_neg_one_iff (x : ℝ) : ternary x = -1 ↔ x < -(1 / 2 : ℝ) := by
  unfold ternary
  split_ifs with h₁ h₂ <;> norm_num <;> linarith

theorem ternary_eq_zero_iff (x : ℝ) :
    ternary x = 0 ↔ -(1 / 2 : ℝ) ≤ x ∧ x ≤ 1 / 2 := by
  unfold ternary
  split_ifs with h₁ h₂
  · exact iff_of_false (by norm_num) (fun h ↦ (not_le_of_gt h₁) h.1)
  · exact iff_of_false (by norm_num) (fun h ↦ (not_le_of_gt h₂) h.2)
  · exact iff_of_true rfl ⟨le_of_not_gt h₁, le_of_not_gt h₂⟩

theorem ternary_mem (x : ℝ) : ternary x = -1 ∨ ternary x = 0 ∨ ternary x = 1 := by
  unfold ternary
  split_ifs <;> simp

/-- The explicit tie rule is a nearest-point quantizer on the three code levels. -/
theorem ternary_nearest (x y : ℝ) (hy : y = -1 ∨ y = 0 ∨ y = 1) :
    |x - ternary x| ≤ |x - y| := by
  apply sq_le_sq.mp
  unfold ternary
  split_ifs with h₁ h₂ <;> rcases hy with rfl | rfl | rfl <;> nlinarith

theorem ternary_neg (x : ℝ) : ternary (-x) = -ternary x := by
  rcases ternary_mem x with h | h | h
  · have hx := (ternary_eq_neg_one_iff x).mp h
    rw [h, neg_neg, ternary_eq_one_iff]
    linarith
  · obtain ⟨hlo, hhi⟩ := (ternary_eq_zero_iff x).mp h
    rw [h, neg_zero, ternary_eq_zero_iff]
    constructor <;> linarith
  · have hx := (ternary_eq_one_iff x).mp h
    rw [h, ternary_eq_neg_one_iff]
    linarith

variable {m k n : Type*}

noncomputable def roundMatrix (M : Matrix m n ℝ) : Matrix m n ℝ :=
  M.map ternary

@[simp] theorem roundMatrix_apply (M : Matrix m n ℝ) (i : m) (j : n) :
    roundMatrix M i j = ternary (M i j) := rfl

def TernaryMatrix (M : Matrix m n ℝ) : Prop :=
  ∀ i j, M i j = -1 ∨ M i j = 0 ∨ M i j = 1

theorem roundMatrix_ternary (M : Matrix m n ℝ) : TernaryMatrix (roundMatrix M) :=
  fun i j ↦ ternary_mem (M i j)

noncomputable def matrixLoss [Fintype m] [Fintype n] (K Z : Matrix m n ℝ) : ℝ :=
  ∑ i, ∑ j, (K i j - Z i j) ^ 2

open scoped Matrix in
/-- Transposition preserves squared Frobenius loss. -/
theorem matrixLoss_transpose [Fintype m] [Fintype n] (K Z : Matrix m n ℝ) :
    matrixLoss Kᵀ Zᵀ = matrixLoss K Z :=
  Finset.sum_comm

theorem matrixLoss_nonneg [Fintype m] [Fintype n] (K Z : Matrix m n ℝ) :
    0 ≤ matrixLoss K Z := by
  unfold matrixLoss
  positivity

def ProductAlphabet [Fintype k] (Z : Matrix m n ℝ) : Prop :=
  ∃ (U : Matrix m k ℝ) (V : Matrix k n ℝ),
    TernaryMatrix U ∧ TernaryMatrix V ∧ U * V = Z

/-- Rounding an exact square real factorization of the target gives this representative. -/
def Attainable [Fintype n] (K Z : Matrix n n ℝ) : Prop :=
  ∃ (X Y : Matrix n n ℝ), X * Y = K ∧ roundMatrix X * roundMatrix Y = Z

theorem attainable_mem_alphabet [Fintype n] {K Z : Matrix n n ℝ}
    (h : Attainable K Z) : ProductAlphabet (k := n) Z := by
  obtain ⟨X, Y, _, hround⟩ := h
  exact ⟨_, _, roundMatrix_ternary X, roundMatrix_ternary Y, hround⟩

/-- For an invertible square target, exact refactorization is precisely the inner gauge orbit. -/
theorem attainable_iff_gauge [Fintype n] [DecidableEq n]
    {A B Z : Matrix n n ℝ} (hK : IsUnit (A * B).det) :
    Attainable (A * B) Z ↔ ∃ G : Matrix n n ℝ, IsUnit G.det ∧
      roundMatrix (A * G) * roundMatrix (G⁻¹ * B) = Z := by
  constructor
  · rintro ⟨X, Y, hXY, hround⟩
    have hA : IsUnit A.det := by
      rw [Matrix.det_mul] at hK
      exact isUnit_of_mul_isUnit_left hK
    have hX : IsUnit X.det := by
      rw [← hXY, Matrix.det_mul] at hK
      exact isUnit_of_mul_isUnit_left hK
    let G := A⁻¹ * X
    have hG : IsUnit G.det := by
      rw [show G = A⁻¹ * X from rfl, Matrix.det_mul]
      exact (Matrix.isUnit_nonsing_inv_det A hA).mul hX
    have hleft : A * G = X := Matrix.mul_nonsing_inv_cancel_left A X hA
    have hright : G⁻¹ * B = Y := by
      calc
        G⁻¹ * B = G⁻¹ * (A⁻¹ * (A * B)) := by
          rw [Matrix.nonsing_inv_mul_cancel_left A B hA]
        _ = G⁻¹ * (G * Y) := by rw [← hXY, ← Matrix.mul_assoc A⁻¹ X Y]
        _ = Y := Matrix.nonsing_inv_mul_cancel_left G Y hG
    exact ⟨G, hG, by simpa only [hleft, hright] using hround⟩
  · rintro ⟨G, hG, hround⟩
    exact ⟨A * G, G⁻¹ * B, by rw [← Matrix.mul_assoc, Matrix.mul_nonsing_inv_cancel_right G A hG],
      hround⟩

end FixedGridQuantization

module

public import FixedGridQuantization.Coupled.Alphabet
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-! Normalizing all possible real factorizations of the adjacent rounded code. -/

@[expose] public section

namespace FixedGridQuantization.Coupled

noncomputable def adjacentCode : Mat₂ := !![2, 1; 1, 1]
noncomputable def adjacentFactor : Mat₂ := !![1, 1; 1, 0]

private theorem code_product_le_one (x y : ℝ) : ternary x * ternary y ≤ 1 := by
  rcases ternary_mem x with h | h | h <;> rcases ternary_mem y with k | k | k <;>
    rw [h,k] <;> norm_num

private theorem code_positive_pair (x y : ℝ) (h : ternary x * ternary y = 1) :
    ternary x = ternary y ∧ (ternary x = 1 ∨ ternary x = -1) := by
  rcases ternary_mem x with u | u | u <;> rcases ternary_mem y with v | v | v <;>
    rw [u,v] at h ⊢ <;> norm_num at *

private theorem ternary_sign {s : ℝ} (hs : s=1 ∨ s = -1) (x : ℝ) :
    ternary (s*x) = s*ternary x := by
  rcases hs with rfl | rfl <;> simp [ternary_neg]

private theorem rescale_signs (X Y : Mat₂) (s : Fin 2 → ℝ) (hs : ∀ j, s j=1 ∨ s j = -1) :
    (Matrix.of fun i j ↦ s j * X i j) * (Matrix.of fun j l ↦ s j * Y j l) = X*Y := by
  ext i l
  simp only [Matrix.mul_apply, Matrix.of_apply]
  apply Finset.sum_congr rfl
  intro j _
  rcases hs j with h | h <;> rw [h] <;> ring

/-- The first output entry equal to 2 fixes a common sign in each inner channel. -/
private theorem first_signs {K : Mat₂} (h : Attainable K adjacentCode) :
    ∃ X Y : Mat₂, X*Y=K ∧ roundMatrix X * roundMatrix Y = adjacentCode ∧
      (∀ j, ternary (X 0 j) = 1) ∧ (∀ j, ternary (Y j 0) = 1) := by
  obtain ⟨A, B, hK, hround⟩ := h
  have hsum : ternary (A 0 0)*ternary (B 0 0) + ternary (A 0 1)*ternary (B 1 0) = 2 := by
    simpa [adjacentCode, Matrix.mul_apply, Fin.sum_univ_two] using
      congrArg (fun M : Mat₂ ↦ M 0 0) hround
  have he (j : Fin 2) : ternary (A 0 j) = ternary (B j 0) ∧
      (ternary (A 0 j)=1 ∨ ternary (A 0 j) = -1) := by
    apply code_positive_pair
    fin_cases j <;> dsimp <;>
      linarith only [hsum, code_product_le_one (A 0 0) (B 0 0),
        code_product_le_one (A 0 1) (B 1 0)]
  let s (j : Fin 2) := ternary (A 0 j)
  have hs (j : Fin 2) : s j=1 ∨ s j = -1 := (he j).2
  let X : Mat₂ := Matrix.of fun i j ↦ s j * A i j
  let Y : Mat₂ := Matrix.of fun j l ↦ s j * B j l
  have hx : roundMatrix X = Matrix.of fun i j ↦ s j * roundMatrix A i j := by
    ext i j; exact ternary_sign (hs j) _
  have hy : roundMatrix Y = Matrix.of fun j l ↦ s j * roundMatrix B j l := by
    ext j l; exact ternary_sign (hs j) _
  refine ⟨X, Y, (rescale_signs A B s hs).trans hK, ?_, ?_, ?_⟩
  · rw [hx, hy, rescale_signs _ _ s hs, hround]
  · intro j
    change ternary (s j * A 0 j) = 1
    rw [ternary_sign (hs j)]
    change s j * s j = 1
    rcases hs j with h | h <;> rw [h] <;> norm_num
  · intro j
    change ternary (s j * B j 0) = 1
    rw [ternary_sign (hs j), ← (he j).1]
    change s j * s j = 1
    rcases hs j with h | h <;> rw [h] <;> norm_num

private theorem one_sum (x y : ℝ) (h : ternary x + ternary y = 1) :
    (ternary x = 1 ∧ ternary y = 0) ∨ (ternary x = 0 ∧ ternary y = 1) := by
  rcases ternary_mem x with u | u | u <;> rcases ternary_mem y with v | v | v <;>
    rw [u,v] at h ⊢ <;> norm_num at *

/-- Every realizing pair can be taken in the two canonical real cells. The
operations used here are simultaneous inner sign changes and an inner swap. -/
theorem adjacent_canonical_factors {K : Mat₂} (h : Attainable K adjacentCode) :
    ∃ X Y : Mat₂, X*Y=K ∧ roundMatrix X=adjacentFactor ∧ roundMatrix Y=adjacentFactor := by
  obtain ⟨A,B,hK,hr,ha,hb⟩ := first_signs h
  have e (i l : Fin 2) := congrArg (fun M : Mat₂ ↦ M i l) hr
  have row : ternary (A 1 0) + ternary (A 1 1) = 1 := by
    simpa [Matrix.mul_apply, Fin.sum_univ_two, adjacentCode, hb] using e 1 0
  have col : ternary (B 0 1) + ternary (B 1 1) = 1 := by
    simpa [Matrix.mul_apply, Fin.sum_univ_two, adjacentCode, ha] using e 0 1
  have diag : ternary (A 1 0)*ternary (B 0 1) + ternary (A 1 1)*ternary (B 1 1) = 1 := by
    simpa [Matrix.mul_apply, Fin.sum_univ_two, adjacentCode] using e 1 1
  rcases one_sum _ _ row with ⟨a₀,a₁⟩ | ⟨a₀,a₁⟩ <;>
    rcases one_sum _ _ col with ⟨b₀,b₁⟩ | ⟨b₀,b₁⟩
  · refine ⟨A, B, hK, ?_, ?_⟩
    · ext i j
      fin_cases i <;> fin_cases j <;> simp [adjacentFactor, ha, a₀, a₁]
    · ext i j
      fin_cases i <;> fin_cases j <;> simp [adjacentFactor, hb, b₀, b₁]
  · rw [a₀,a₁,b₀,b₁] at diag; norm_num at diag
  · rw [a₀,a₁,b₀,b₁] at diag; norm_num at diag
  · refine ⟨A.submatrix id Fin.rev, B.submatrix Fin.rev id, ?_, ?_, ?_⟩
    · rw [← hK]
      ext i l
      simp [Matrix.mul_apply, Fin.sum_univ_two, add_comm]
    · ext i j
      fin_cases i <;> fin_cases j <;> simp [adjacentFactor, ha, a₀, a₁]
    · ext i j
      fin_cases i <;> fin_cases j <;> simp [adjacentFactor, hb, b₀, b₁]

end FixedGridQuantization.Coupled

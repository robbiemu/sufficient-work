module

public import FixedGridQuantization.Determinant.Symmetric
import Mathlib.Tactic.Ring

/-! The Frobenius loss of a two-level target in terms of its output deficits. -/

@[expose] public section

open scoped BigOperators Matrix

namespace FixedGridQuantization.Depressed

variable {n : Type*} [Fintype n] [DecidableEq n]

/-- The diagonal depression and the common offset pair with the trace and sum
of the deficit matrix of any candidate product. -/
theorem loss_expansion (K Z : Matrix n n ℝ) {δ ε : ℝ}
    (hK : K = twoLevel (-δ) ((Fintype.card n : ℝ)-ε)) :
    let k : ℝ := Fintype.card n
    let D (i j : n) := k-Z i j
    matrixLoss K Z - matrixLoss K (allMaximum n) =
      matrixLoss (allMaximum n) Z - 2*δ*(∑ i, D i i) - 2*ε*(∑ i, ∑ j, D i j) := by
  let k : ℝ := Fintype.card n
  let D (i j : n) := k-Z i j
  let I (i j : n) : ℝ := if i=j then 1 else 0
  have he (i j : n) : (K i j-Z i j)^2-(K i j-k)^2 =
      (D i j)^2-2*δ*(I i j*D i j)-2*ε*D i j := by
    rw [hK]
    change ((-δ)*(1 : Matrix n n ℝ) i j + (k-ε)*1-Z i j)^2 -
      ((-δ)*(1 : Matrix n n ℝ) i j + (k-ε)*1-k)^2 = _
    dsimp only [D,I,Matrix.one_apply]
    ring
  have hId (i : n) : ∑ j, I i j*D i j = D i i := by simp [I,ite_mul]
  simp only [matrixLoss, allMaximum, Matrix.of_apply]
  rw [← Finset.sum_sub_distrib]
  calc
    _ = ∑ i, ∑ j, (D i j^2 -2*δ*(I i j*D i j)-2*ε*D i j) := by
      refine Finset.sum_congr rfl fun i _ ↦ ?_
      rw [← Finset.sum_sub_distrib]
      exact Finset.sum_congr rfl fun j _ ↦ he i j
    _ = _ := by
      change _ = (∑ i, ∑ j, D i j^2)-2*δ*(∑ i,D i i)-2*ε*(∑ i, ∑ j, D i j)
      simp_rw [Finset.sum_sub_distrib,← Finset.mul_sum,hId]

end FixedGridQuantization.Depressed

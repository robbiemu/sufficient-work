module

public import WalshSigns.Scan.Rough.Conditional
public import Mathlib.Analysis.SpecialFunctions.Trigonometric.Series
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.BigOperators.Field
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.Ring

/-! One oriented row. Conditional scores are products of scalar factors. This
requires two exponentials for an unresolved factor and one for a fixed factor. -/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Rough

open CappedEnergy (IsSign)

variable {q : ℕ}

/-- The increment of V from the current table of bin sums. -/
def variance (z : Fin q → ℝ) : ℝ := ∑ k, (z k / q) ^ 2

/-- Increment of the signed row sum after fixing all bins. -/
def jump (z δ : Fin q → ℝ) : ℝ := ∑ k, z k / q * δ k

def term (a x V : ℝ) : ℝ := Real.exp (a * x - a ^ 2 * V / 2)

def factor (t b : ℝ) : ℝ :=
  if b = 0 then Real.cosh t else Real.exp (t * b)

def rowScore (a x V : ℝ) (z δ : Fin q → ℝ) : ℝ :=
  term a x (V + variance z) * ∏ k, factor (a * (z k / q)) (δ k)

theorem rowScore_conditional (a x V : ℝ) (z : Fin q → ℝ) :
    Conditional (rowScore a x V z) := by
  refine Conditional.scale _ (Conditional.product (fun k => factor (a * (z k / q))) ?_)
  intro k
  simp [factor, Real.cosh_eq]
  ring

theorem rowScore_zero (a x V : ℝ) (z : Fin q → ℝ) :
    rowScore a x V z 0 ≤ term a x V := by
  have hm : (∏ k, Real.cosh (a * (z k / q))) ≤ Real.exp (a ^ 2 * variance z / 2) := by
    calc
      _ ≤ ∏ k, Real.exp ((a * (z k / q)) ^ 2 / 2) :=
        Finset.prod_le_prod₀ (fun _ _ => (Real.cosh_pos _).le)
          (fun _ _ => Real.cosh_le_exp_half_sq _)
      _ = _ := by
        rw [← Real.exp_sum, variance, Finset.mul_sum, Finset.sum_div]
        congr 1
        exact Finset.sum_congr rfl fun _ _ => by rw [mul_pow]
  simp only [rowScore, factor, Pi.zero_apply, ite_true, term]
  refine (mul_le_mul_of_nonneg_left hm (Real.exp_pos _).le).trans_eq ?_
  rw [← Real.exp_add]
  congr 1
  ring

theorem rowScore_fixed (a x V : ℝ) (z δ : Fin q → ℝ)
    (hd : ∀ k, IsSign (δ k)) :
    rowScore a x V z δ = term a (x + jump z δ) (V + variance z) := by
  have hn (k : Fin q) : δ k ≠ 0 := by rcases hd k with h | h <;> simp [h]
  simp only [rowScore, factor, ite_eq_right (hn _), term]
  rw [← Real.exp_sum, ← Real.exp_add, jump, mul_add a x, Finset.mul_sum]
  simp only [mul_assoc, sub_add_eq_add_sub]

end WalshSigns.Scan.Rough

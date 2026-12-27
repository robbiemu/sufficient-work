module

public import CalibrationInformation.Necessary.Physical
public import Mathlib.Basic.Real.Basic
public import Mathlib.Data.Rat.BigOperators
public import Mathlib.Logic.Equiv.Fin.Basic

/-! The native flattened row address has quotient equal to its tile and
remainder equal to its position in that tile. Casting the rational loss gives
the exact real squared loss of these flattened matrix products. -/

@[expose] public section

namespace CalibrationInformation.Necessary

open Finset

variable {g k : ℕ}

def rowAddress (g : ℕ) : Fin g × Fin 64 ≃ Fin (64*g) :=
  finProdFinEquiv.trans (finCongr (Nat.mul_comm g 64))

theorem rowAddress_tile (r : Fin (64*g)) : ((rowAddress g).symm r).1.val = r.val / 64 := rfl
theorem rowAddress_slot (r : Fin (64*g)) : ((rowAddress g).symm r).2.val = r.val % 64 := rfl

noncomputable def realResidual (b : NativeBank g k) (x : Source g) (t : Bool)
    (s : Finset (Fin g)) (r : Fin (64*g)) (j : Fin 32) : ℝ :=
  let p := (rowAddress g).symm r
  let w := b.weight p.1 p.2
  let a := b.input x t j
  (∑ z, (w z : ℝ) * (a z : ℝ)) -
    ∑ z, (atCode (encode (if p.1 ∈ s then 7 else 8) 7 w) z : ℝ) *
      (atCode (encode 127 127 a) z : ℝ)

noncomputable def realLoss (b : NativeBank g k) (x : Source g) (t : Bool)
    (s : Finset (Fin g)) : ℝ := ∑ r : Fin (64*g), ∑ j : Fin 32, realResidual b x t s r j ^ 2

private theorem real_entry (b : NativeBank g k) (x : Source g) (t : Bool)
    (s : Finset (Fin g)) (i : Fin g) (r : Fin 64) (j : Fin 32) :
    ((b.target x t i r j - b.estimate x (decide (i ∈ s)) t i r j : ℚ) : ℝ) =
      realResidual b x t s (rowAddress g (i,r)) j := by
  by_cases h : i ∈ s <;>
    simp only [Bank.target, Bank.estimate, realResidual, Equiv.symm_apply_apply, h, decide_true,
      decide_false, Bool.false_eq_true, ↓reduceIte, Rat.cast_sub, Rat.cast_sum, Rat.cast_mul]

theorem real_loss_exact (b : NativeBank g k) (x : Source g) (t : Bool) (s : Finset (Fin g)) :
    (b.loss x t s : ℝ) = realLoss b x t s := by
  calc
    _ = ∑ i : Fin g, ∑ r : Fin 64, ∑ j : Fin 32,
        (((b.target x t i r j - b.estimate x (decide (i ∈ s)) t i r j : ℚ) : ℝ))^2 := by
      rw [Bank.loss, Rat.cast_sum]
      apply sum_congr rfl
      intro i _
      by_cases h : i ∈ s <;>
        simp only [h, decide_true, decide_false, ↓reduceIte, Bank.tileCost, Rat.cast_sum, pow_two, Rat.cast_mul]
    _ = ∑ p : Fin g × Fin 64, ∑ j : Fin 32, realResidual b x t s (rowAddress g p) j ^ 2 := by
      rw [Fintype.sum_prod_type]
      simp only [real_entry]
    _ = _ := (rowAddress g).sum_comp fun r ↦ ∑ j : Fin 32, realResidual b x t s r j ^ 2

end CalibrationInformation.Necessary

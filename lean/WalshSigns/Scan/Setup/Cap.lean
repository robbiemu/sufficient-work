module

public import WalshSigns.Scan.Setup.Field
public import WalshSigns.Research.Cap
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! # The cap and its two budgets

With the chosen degree, the cap's interval ends at exactly 4D². The
height controls both the accumulated excess and the final charge.
-/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Setup

open Parameters

def degree (m d : ℕ) := 4 * Dn m d ^ 2 * (10000 * L m d ^ 4)

variable {m d n : ℕ} (hm : 0 < m) (hd : 0 < d)

def cap (hm : 0 < m) (hd : 0 < d) : CappedEnergy.Cap where
  η := 1 / (10000 * (L m d : ℝ) ^ 4)
  N := degree m d
  pos := by have := L_pos hm hd; positivity
  degree := by
    have := Dn_pos hm hd
    have := L_pos hm hd
    unfold degree
    positivity

theorem eta_eq : (cap hm hd).η = 1 / (10^4 * (L m d : ℝ)^4) := by
  norm_num [cap]

theorem limit_eq : (cap hm hd).limit = 4 * (params m d).D ^ 2 := by
  have := L_pos hm hd
  change ((4 * Dn m d ^ 2 * (10000 * L m d ^ 4) : ℕ) : ℝ) *
      (1 / (10000 * (L m d : ℝ)^4)) = 4 * (Dn m d : ℝ)^2
  push_cast
  field_simp

theorem covers : (params m d).D ^ 2 ≤ (cap hm hd).limit := by
  rw [limit_eq]
  linarith only [sq_nonneg (params m d).D]

theorem depth (hn : n ≤ 2 * L m d) :
    1 + n * (4 / (cap hm hd).η) ≤ (params m d).D := by
  have hl : (1 : ℝ) ≤ L m d := by exact_mod_cast L_pos hm hd
  have hn' : (n : ℝ) ≤ 2 * (L m d : ℝ) := by exact_mod_cast hn
  change 1 + n * (4 / (1 / (10000 * (L m d : ℝ)^4))) ≤ _
  rw [D_eta, one_div, div_inv_eq_mul, div_inv_eq_mul]
  have h₄ := one_le_pow₀ hl (n := 4)
  nlinarith only [mul_le_mul_of_nonneg_right hn' (pow_nonneg (Nat.cast_nonneg (L m d)) 4),
    one_le_mul_of_one_le_of_one_le hl h₄]

include hm hd in
theorem slack (hn : n ≤ 2 * L m d) :
    n * (1 / (2 * (L m d : ℝ))) ≤ 1 := by
  have := L_pos hm hd
  rw [← mul_div_assoc, mul_one, div_le_one (by positivity)]
  exact_mod_cast hn

end WalshSigns.Scan.Setup

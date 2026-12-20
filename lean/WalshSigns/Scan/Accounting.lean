module

public import WalshSigns.Scan.Accounting.Polynomial
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! # The logarithmic factor in the two selection theorems -/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Accounting

open Parameters (L)

/-- The same coefficient and exponent serve both representations. -/
def Uniform (C k : ℕ) : Prop :=
  ∀ {m d : ℕ}, 0 < m → 0 < d → ∀ B : ℕ, ((B * overhead (L m d) : ℕ) : ℝ) ≤
    C * (B : ℝ) * Real.log (4 * (m : ℝ) * d) ^ k

theorem uniform : ∃ C k : ℕ, Uniform C k := by
  obtain ⟨c, k, h⟩ := overhead_bound
  refine ⟨c * 8^k, k, ?_⟩
  intro m d hm hd B
  have h₁ : (overhead (L m d) : ℝ) ≤ (c : ℝ) * (L m d : ℝ) ^ k := by
    exact_mod_cast h _ (Parameters.L_pos hm hd)
  have h₂ := pow_le_pow_left₀ (Nat.cast_nonneg _) (Parameters.L_le_log hm hd) k
  rw [Nat.cast_mul]
  calc
    _ ≤ (B : ℝ) * (c * (8 * Real.log (4 * (m : ℝ) * d)) ^ k) :=
      mul_le_mul_of_nonneg_left
        (h₁.trans (mul_le_mul_of_nonneg_left h₂ (Nat.cast_nonneg _))) (Nat.cast_nonneg _)
    _ = _ := by push_cast; rw [mul_pow]; ring

/-- At positive degree k use t = min(m,d) for a table and t = d for a
circuit. The integer exponent bounds magnitudes. An explicit sign and
the endpoint of the inclusive range need at most two further bits. -/
theorem register_le {m d k a t : ℕ}
    (hm : 0 < m) (hd : 0 < d) (hk : 0 < k) (ht : 0 < t) (ha : a ≤ 2*t) :
    (Packing.registerBits (Setup.precision m d) k a : ℝ) ≤
      1600512 * (t : ℝ) * (k : ℝ)^2 * Real.log (4 * (m : ℝ) * d) := by
  have h₀ := Parameters.L_pos hm hd
  have h₁ : a+1 ≤ 3*t := by omega
  have h₂ : Setup.precision m d + 1 ≤ 521 * L m d := by
    unfold Setup.precision Setup.inputBits
    omega
  have h₃ : k+1 ≤ 2*k := by omega
  have h : Packing.registerBits (Setup.precision m d) k a ≤
      32*(3*t)*(521*L m d)*(2*k)^2 :=
    Nat.mul_le_mul (Nat.mul_le_mul (Nat.mul_le_mul_left 32 h₁) h₂) (Nat.pow_le_pow_left h₃ _)
  refine (Nat.cast_le (α := ℝ) |>.mpr h).trans ?_
  push_cast
  exact le_trans (le_of_eq (by ring :
    (32:ℝ)*(3*t)*(521*L m d)*(2*k)^2 = (200064*t*(k:ℝ)^2) * L m d))
    ((mul_le_mul_of_nonneg_left (Parameters.L_le_log hm hd) (by positivity)).trans_eq (by ring))

/-- The sign and an inclusive magnitude endpoint cost two more bits.
Only data registers of the packed computation are counted. -/
def SignedWidth (peak t m d k : ℕ) : Prop :=
  ∃ e : ℕ, peak ≤ 2^e ∧ ((e+2 : ℕ) : ℝ) ≤
    1600512 * (t : ℝ) * (k : ℝ)^2 * Real.log (4 * (m : ℝ) * d) + 2

theorem signedWidth {peak m d k a t : ℕ}
    (hm : 0 < m) (hd : 0 < d) (hk : 0 < k) (ht : 0 < t) (ha : a ≤ 2*t)
    (h : peak ≤ Evaluate.peak m d k a) : SignedWidth peak t m d k := by
  refine ⟨_, h, ?_⟩
  rw [Nat.cast_add, Nat.cast_ofNat]
  exact add_le_add_left (register_le hm hd hk ht ha) 2

end WalshSigns.Scan.Accounting

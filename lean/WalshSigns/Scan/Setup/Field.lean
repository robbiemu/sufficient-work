module

public import WalshSigns.Scan.Hash
public import WalshSigns.Scan.Parameters.Bounds
public import WalshSigns.Scan.Primes
public import Mathlib.Data.Nat.Log
import Mathlib.Analysis.Complex.ExponentialBounds
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! # Sizing the field for all levels

The hash family is chosen before the walk. Both the field and the number
of digits are polynomial in the logarithmic scale L. Even for d = 1 we
use a positive threshold, so no zero-sized field occurs.
-/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Setup

open Parameters

def bits (d : ℕ) := Nat.clog 2 (8*d+1)

def start (m d : ℕ) := 10000 * L m d ^ 4 * bits d

def q (m d : ℕ) := Primes.nextPrime (start m d)

variable {m d : ℕ} (hm : 0 < m) (hd : 0 < d)

include hm hd

theorem dimensions : 128*m*d ≤ 2^(2*L m d) := by
  have h : 128 * (m : ℝ) * d ≤ 2^(2*L m d) := by
    refine (exp_L_ge hm hd).trans ?_
    rw [← mul_one (L m d : ℝ), Real.exp_nat_mul, pow_mul]
    exact pow_le_pow_left₀ (Real.exp_pos _).le (by linarith only [Real.exp_one_lt_three]) _
  exact_mod_cast h

theorem bits_le : bits d ≤ 2 * L m d := by
  apply Nat.clog_le_of_le_pow
  have h := dimensions hm hd
  rw [mul_assoc] at h
  have := Nat.le_mul_of_pos_left d hm
  omega

theorem start_pos : 0 < start m d := by
  have hb : 0 < bits d := Nat.clog_pos (by decide) (by omega)
  have := L_pos hm hd
  unfold start
  positivity

theorem q_prime : (q m d).Prime := (Primes.nextPrime_spec (start_pos hm hd)).2.1

theorem start_le : start m d ≤ q m d := (Primes.nextPrime_spec (start_pos hm hd)).2.2

theorem q_le : q m d ≤ 40000 * L m d ^ 5 := by
  calc
    _ ≤ 2 * start m d := (Primes.nextPrime_spec (start_pos hm hd)).1
    _ ≤ 2 * (10000 * L m d ^ 4 * (2 * L m d)) :=
      Nat.mul_le_mul_left 2 (Nat.mul_le_mul_left _ (bits_le hm hd))
    _ = _ := by ring

theorem q_lt_exp : (q m d : ℝ) < Real.exp (11 * L m d) := by
  have hL : 5 ≤ (L m d : ℝ) := by exact_mod_cast L_ge hm hd
  have h0 : 0 < (L m d : ℝ) := by linarith
  have h₁ : (q m d : ℝ) ≤ (2:ℝ)^16 * (L m d : ℝ)^5 := by
    exact_mod_cast (q_le hm hd).trans (Nat.mul_le_mul_right _ (by decide : 40000 ≤ 2^16))
  refine h₁.trans_lt ?_
  rw [← Real.log_lt_iff_lt_exp (by positivity), Real.log_mul (by positivity) (by positivity),
    Real.log_pow, Real.log_pow, Nat.cast_ofNat, Nat.cast_ofNat]
  linarith only [Real.log_two_lt_d9, Real.log_le_sub_one_of_pos h0, hL]

def maps {m d : ℕ} (hm : 0 < m) (hd : 0 < d) (n : ℕ) :
    Rough.Maps (q m d) (CappedEnergy.Slots n) :=
  @Hash.maps (q m d) ⟨(q_prime hm hd).ne_zero⟩ n

/-- The depth bound controls the collision count at every smaller level. -/
theorem sparse {i : ℕ} (hi : i ≤ bits d) :
    Rough.Scattered (1 / (10000 * (L m d : ℝ)^4)) (maps hm hd i) := by
  let _ : Fact (q m d).Prime := ⟨q_prime hm hd⟩
  refine Hash.scattered (q := q m d) (n := i) ?_
  rw [← mul_div_assoc, mul_one, le_div_iff₀ (by have := L_pos hm hd; positivity), mul_comm]
  exact_mod_cast (Nat.mul_le_mul_left _ hi).trans (start_le hm hd)

end WalshSigns.Scan.Setup

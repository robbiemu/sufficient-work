module

public import CalibrationInformation.Payload
public import CalibrationInformation.Necessary.Bank

import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Read finite BF16 source fields and binary16 scale fields in the integer
units used by the packet. This includes subnormal and signed zero values. -/

@[expose] public section

noncomputable section

namespace CalibrationInformation.Payload.Native

open Finset

open Necessary

def raw (w : BFloat) : Raw where
  mantissa := (if w.negative then -1 else 1) *
    (if w.exponent = 0 then (w.fraction.val : ℤ) else 128 + (w.fraction.val : ℤ))
  precision := by
    have := w.fraction.isLt
    unfold Fits
    rw [abs_lt]
    split_ifs <;> norm_num <;> omega
  exponent := ⟨w.exponent.val - 1, by omega⟩

theorem raw_value (w : BFloat) : w.value = ((raw w).units : ℚ) / 2^133 := by
  obtain ⟨b,e,f⟩ := w
  cases b <;> by_cases h : e = 0 <;>
    simp [BFloat.value, BFloat.units, raw, Raw.units, h] <;> ring

/-- A normal binary16 word's least bit has exponent (field − 25). -/
def ticks (w : HalfWord) : ℕ :=
  let e := w.val / 1024
  let f := w.val % 1024
  if e = 0 then f else (1024 + f) * 2^(e-1)

theorem ticks_lt (w : HalfWord) : ticks w < 2^40 := by
  simp only [ticks]
  split
  · omega
  · have h₁ : 1024 + w.val % 1024 < 2048 := by omega
    have h₂ : 2^(w.val/1024-1) ≤ 2^29 :=
      Nat.pow_le_pow_right (by decide) (by omega)
    exact lt_of_le_of_lt (Nat.mul_le_mul_left _ h₂)
      (show (1024 + w.val % 1024)*2^29 < 2048*2^29 from
        Nat.mul_lt_mul_of_pos_right h₁ (by decide))

theorem ticks_value (w : HalfWord) : halfValue w = (ticks w : ℚ)/2^24 := by
  simp only [halfValue, ticks]
  split
  · rfl
  · rename_i hn
    rw [Nat.cast_mul,Nat.cast_add,Nat.cast_pow,Nat.cast_ofNat,Nat.cast_ofNat,
      ← zpow_natCast (2 : ℚ) (w.val/1024-1)]
    have h : ((w.val/1024 : ℕ) : ℤ)-25 = (((w.val/1024-1 : ℕ) : ℤ) - 24) := by omega
    rw [h, zpow_sub₀ (by norm_num : (2:ℚ) ≠ 0)]
    simp only [zpow_ofNat, mul_div_assoc]

theorem code_bound (cap bits : ℕ) (h : cap < 2^bits) (s x : ℚ) :
    Fits bits (code cap s x) := by
  have hc : (min cap (roundMag (|x|/s)) : ℕ) < 2^bits := lt_of_le_of_lt (min_le_left _ _) h
  unfold Fits Necessary.code
  split <;> simp only [neg_mul,one_mul,abs_neg,Nat.abs_cast] <;> exact_mod_cast hc

end CalibrationInformation.Payload.Native

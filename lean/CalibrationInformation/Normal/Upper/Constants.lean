module

public import CalibrationInformation.Normal.Upper.Geometry
public meta import CalibrationInformation.Normal.Upper.Geometry
import Mathlib.Tactic.Eval

/-! Reify five integer totals for each task. Their links to the public
linear forms are checked by reduction of the finite sparse bank. -/

@[expose] public section

namespace CalibrationInformation.Normal.Upper

def publicProfile (t : Bool) : Profile :=
  if t then (eval% profile true) else (eval% profile false)

set_option maxRecDepth 16000 in
set_option maxHeartbeats 8000000 in
theorem public_profile (t : Bool) : profile t = publicProfile t := by
  cases t <;> decide +kernel

def startGain (t : Bool) : ℤ := (publicProfile t).1 + (publicProfile t).2.1 +
  (publicProfile t).2.2.2.1

def privateLow (t : Bool) : ℤ := (publicProfile t).2.2.2.1

theorem start_eq (t : Bool) : startGain t = origin t := by
  rw [startGain, ← public_profile]
  rfl

theorem privateLow_eq (t : Bool) : privateLow t = privateEnd false t := by
  rw [privateLow, ← public_profile]
  rfl

theorem profile_arithmetic (t : Bool) :
    sharedEnd true t - sharedEnd false t = 32*(lastShift : ℤ) ∧
    privateEnd true t - privateEnd false t = 32*(topDigit : ℤ) ∧
    32 ∣ sharedEnd false t + privateEnd false t ∧
    (if t then -(knownGain t + sharedEnd true t + privateEnd true t)
      else origin t) ≥ 80192465*2^88 := by
  change (profile t).2.2.1 - (profile t).2.1 = _ ∧
    (profile t).2.2.2.2 - (profile t).2.2.2.1 = _ ∧
    32 ∣ (profile t).2.1 + (profile t).2.2.2.1 ∧
    _ ≤ (if t then -((profile t).1 + (profile t).2.2.1 + (profile t).2.2.2.2)
      else (profile t).1 + (profile t).2.1 + (profile t).2.2.2.1)
  rw [public_profile]
  cases t <;> decide +kernel

end CalibrationInformation.Normal.Upper

namespace CalibrationInformation.Normal

open Upper

theorem separated : Separated := by
  intro t x hx
  obtain ⟨zlo,zhi⟩ := common_gain_bounds hx
  obtain ⟨_,spread,_,absolute⟩ := profile_arithmetic t
  have width : 32*(topDigit : ℤ) ≤ 1277318*2^88 := by decide +kernel
  cases t
  · refine ⟨knownGain false + commonGain false x + privateEnd false false, ?_, ?_⟩
    · change _ ≤ knownGain false + sharedEnd false false + privateEnd false false at absolute
      omega
    · intro i
      have hp := private_gain_bounds hx i
      rw [gain_decomposition]
      simp only [Bool.false_eq_true, ↓reduceIte]
      omega
  · refine ⟨-(knownGain true + commonGain true x + privateEnd true true), ?_, ?_⟩
    · change _ ≤ -(knownGain true + sharedEnd true true + privateEnd true true) at absolute
      omega
    · intro i
      have hp := private_gain_bounds hx i
      rw [gain_decomposition]
      simp only [↓reduceIte]
      omega

end CalibrationInformation.Normal

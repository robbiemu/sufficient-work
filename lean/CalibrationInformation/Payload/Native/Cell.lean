module

public import CalibrationInformation.Payload.Native.Fields

import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Form a packet cell directly from one weight row and one activation column.
A large source entry forces both weight scales to the same clamped value. -/

@[expose] public section

noncomputable section

namespace CalibrationInformation.Payload.Native

open Finset

open Necessary

abbrev Row (k : ℕ) := Fin k → BFloat

variable {k : ℕ}

def values (w : Row k) : Fin k → ℚ := fun i ↦ (w i).value

def quant (d cap : ℕ) (w : Row k) (i : Fin k) : ℤ :=
  let fields := encode d cap (values w)
  (ticks fields.scale : ℤ) * fields.letters i

theorem quant_value (d cap : ℕ) (w : Row k) (i : Fin k) :
    atCode (encode d cap (values w)) i = (quant d cap w i : ℚ)/2^24 := by
  rw [atCode,ticks_value]
  simp only [quant,Int.cast_mul, Int.cast_natCast, div_mul_eq_mul_div]

theorem quant_fits (d cap bits : ℕ) (h : cap < 2^bits) (w : Row k) (i : Fin k) :
    Fits (40+bits) (quant d cap w i) := by
  let fields := encode d cap (values w)
  exact decoded_fits (w := bits) ⟨ticks fields.scale,ticks_lt _⟩
    ⟨fields.letters i,code_bound cap bits h _ _⟩

private theorem scale_eq (w : Row k) (large : ∃ i, 2^152 ≤ |(raw (w i)).units|) :
    scaleWord 7 (vectorPeak (values w)) = scaleWord 8 (vectorPeak (values w)) := by
  obtain ⟨i,hi⟩ := large
  have : Nonempty (Fin k) := ⟨i⟩
  rw [vectorPeak_nonempty]
  have h : 2^19 ≤ peak (values w) := by
    apply le_trans _ (abs_le_peak _ i)
    rw [values,raw_value,abs_div,abs_of_pos (by positivity : (0:ℚ)<2^133),← Int.cast_abs,
      le_div_iff₀ (by positivity)]
    rw [← pow_add]
    exact_mod_cast hi
  have hn : peak (values w) ≠ 0 := by linarith
  have h7 : 65504 ≤ peak (values w) / (7:ℕ) := by norm_num; linarith
  have h8 : 65504 ≤ peak (values w) / (8:ℕ) := by norm_num; linarith
  rw [scale_at_cap hn h7,scale_at_cap hn h8]

theorem saturated (w : Row k) (large : ∃ i, 2^152 ≤ |(raw (w i)).units|) :
    quant 7 7 w = quant 8 7 w := by
  funext i
  simp only [quant,encode,scale_eq w large]

def cell (w x : Row k) : Cell k where
  weight i := (raw (w i)).units
  input i := (raw (x i)).units
  w7 := quant 7 7 w
  w8 := quant 8 7 w
  x8 := quant 127 127 x
  rawWeight _ := Raw.bound _
  rawInput _ := Raw.bound _
  decoded7 := quant_fits 7 7 3 (by decide) w
  decoded8 := quant_fits 8 7 3 (by decide) w
  decodedInput := quant_fits 127 127 7 (by decide) x
  saturated := saturated w

end CalibrationInformation.Payload.Native

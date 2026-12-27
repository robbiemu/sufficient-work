module

public import CalibrationInformation.Normal.Lower.Source
public import CalibrationInformation.Normal.Bank.Domain
import Mathlib.Tactic.FinCases

/-! Pointwise certificates for both raw activation banks, including the two
zero-code endpoints and the perturbed even-letter high drives. -/

@[expose] public section

namespace CalibrationInformation.Normal.Lower

open Finset

def earlyLetter (j : EarlyCol) : Slot → ℤ
  | .inl k => if k = 1 then 127 else 0
  | .inr (.inr (.inl k)) => aCodeAt false (earlyCol j) (10+k.val)
  | _ => 0

def highLetter (t : Bool) (j : HighCol) : Slot → ℤ
  | .inl k => if k = 1 then 127 else 0
  | .inr (.inl _) => if j.val < 3 then 0 else sign t * 127
  | .inr (.inr (.inr (.inl k))) =>
    if k.val < highCount (highCol j) then highCode (highCol j) else 0
  | _ => 0

set_option maxRecDepth 16000 in
set_option maxHeartbeats 1500000 in
theorem early_letters : ∀ t j s,
    aCode t (earlyCol j) (commonAddr (commonPos s)) = earlyLetter j s := by decide +kernel

set_option maxRecDepth 16000 in
set_option maxHeartbeats 1500000 in
theorem high_letters : ∀ t j s,
    aCode t (highCol j) (commonAddr (commonPos s)) = highLetter t j s := by decide +kernel

theorem high_scale : ∀ j, scaleClass (highCol j) = .high := by decide +kernel

theorem cell_zero (s : ScaleClass) : InCell s 0 0 := by cases s <;> decide +kernel

theorem early_drive_cell : ∀ j k,
    InCell (scaleClass (earlyCol j)) (aCodeAt false (earlyCol j) (10+k.val)) (earlyDrive j k) :=
  by decide +kernel

set_option maxRecDepth 16000 in
set_option maxHeartbeats 1000000 in
theorem low_input_cell : ∀ t j d,
    InCell (scaleClass (earlyCol j)) 0 (lowInput t j d) := by decide +kernel

set_option maxRecDepth 8000 in
private theorem signed_steps : ∀ k : Fin 513,
    InCell .high 0 (((k.val : ℤ)-256)*1024) := by decide +kernel

theorem high_zero_cell {v : ℤ} (hv : |v| ≤ 256) : InCell .high 0 (v*1024) := by
  rw [abs_le] at hv
  let k : Fin 513 := ⟨(v+256).toNat, by omega⟩
  have he : (k.val : ℤ)-256 = v := by dsimp [k]; omega
  rw [← he]
  exact signed_steps k

private def driveLetter (j : HighCol) (on : Bool) : ℤ :=
  if on then highCode (highCol j) else 0

private theorem drive_values : ∀ (j : HighCol) (on : Bool) (step : Fin 3),
    (7 ≤ j.val → step = 1) →
    InCell .high (driveLetter j on)
      (driveLetter j on * 524288 + ((step.val : ℤ)-1)*prefixUnit j) := by decide +kernel

theorem high_drive_cell (t : Bool) (j : HighCol) (v : Shared) (hv : v.Valid j) (k : Fin 512) :
    InCell .high (if k.val < highCount (highCol j) then highCode (highCol j) else 0)
      (driveBase j k + sign t * prefixInput v j k) := by
  let e := if k.val < v.length.natAbs then sign t * v.length.sign else 0
  have hsign : -1 ≤ v.length.sign ∧ v.length.sign ≤ 1 := by
    cases v.length <;> simp [Int.sign]
    split <;> omega
  have he : -1 ≤ e ∧ e ≤ 1 := by
    dsimp [e, sign]
    split_ifs <;> omega
  let k' : Fin 3 := ⟨(e+1).toNat, by omega⟩
  have eq : (k'.val : ℤ)-1 = e := by dsimp [k']; omega
  have one (hj : 7 ≤ j.val) : k' = 1 := by
    have hz := hv.2.2.2.1 hj
    apply Fin.ext
    simp [k',e,hz]
  have h := drive_values j (decide (k.val < highCount (highCol j))) k' one
  rw [eq] at h
  convert h using 2 <;> simp [driveBase, driveLetter, e, prefixInput, mul_assoc]

def EarlyAdjust.Valid (u : EarlyAdjust) : Prop :=
  ∀ j, (∀ k, InCell (scaleClass (earlyCol j)) 0 (u.bias j k)) ∧
    (∀ k, InCell (scaleClass (earlyCol j)) 0 (u.drive j k)) ∧
    ∀ k, InCell (scaleClass (earlyCol j)) 0 (u.extra j k)

theorem earlyZero_valid : earlyZero.Valid :=
  fun _ ↦ ⟨fun _ ↦ cell_zero _, fun _ ↦ cell_zero _, fun _ ↦ cell_zero _⟩

private theorem early_common (t : Bool) (d : LowDigits) (e : EarlyAdjust) (he : e.Valid)
    (j : EarlyCol) (s : Slot) :
    InCell (scaleClass (earlyCol j)) (earlyLetter j s) ((earlyColumn t d e j).atSlot s) := by
  rcases s with (k | k | k | k | k)
  · fin_cases k
    · exact cell_zero _
    · exact peak_in_cell _
  · exact (he j).1 k
  · exact early_drive_cell j k
  · exact (he j).2.1 k
  · exact (he j).2.2 k

private theorem high_common (t : Bool) (f : HighFields) (u : HighCol → Shared)
    (j : HighCol) (hu : (u j).Valid j) (s : Slot) :
    InCell (scaleClass (highCol j)) (highLetter t j s) ((highColumn t f u j).atSlot s) := by
  rcases s with (k | k | k | k | k)
  · fin_cases k
    · rw [high_scale]
      exact high_zero_cell (by simpa [abs_mul] using hu.2.1)
    · exact peak_in_cell _
  · rw [high_scale]
    by_cases h : j.val < 3
    · simp only [Column.atSlot, highLetter, highColumn, h, ↓reduceIte]
      rw [← mul_assoc]
      exact high_zero_cell (by simp [abs_mul, hu.2.2.1 k])
    · simp only [Column.atSlot, highLetter, highColumn, h, ↓reduceIte]
      cases t <;> decide +kernel
  · exact cell_zero _
  · rw [high_scale]
    exact high_drive_cell t j (u j) hu k
  · exact cell_zero _

theorem consistent_columns (t : Bool) (v : Col → Column)
    (h₁ : ∀ c, (v c).anchor = aPeak c)
    (hc : ∀ c s, InCell (scaleClass c) (aCode t c (commonAddr (commonPos s))) ((v c).atSlot s))
    (hp : ∀ c i f, InCell (scaleClass c) 0 ((v c).localField i f)) :
    Consistent t (pack v) := by
  apply consistent_of_anchor
  · intro c p
    by_cases h : p.val < 584
    · let j : Common := ⟨p.val,h⟩
      have heq : p = commonAddr (commonPos (splitPos j)) := by
        rw [show commonPos (splitPos j) = j from slotEquiv.right_inv j]
        rfl
      rw [heq]
      simpa only [pack, Column.raw_slot] using hc c (splitPos j)
    · rw [show aCode t c p = 0 from aCode_tail t c (by omega)]
      simp only [pack, Column.raw, h, dite_false]
      split
      · exact hp c _ _
      · exact cell_zero _
  · intro c
    change (v c).raw (commonAddr (commonPos (.inl 1))) = _
    rw [Column.raw_slot]
    exact h₁ c

theorem col_cases {P : Col → Prop} (lo : ∀ j, P (earlyCol j)) (hi : ∀ j, P (highCol j))
    (c : Col) : P c := by
  by_cases h : c.val < 13
  · exact lo ⟨c.val,h⟩
  · let j : HighCol := ⟨c.val-13,by omega⟩
    have he : highCol j = c := Fin.ext (by dsimp [highCol, j]; omega)
    exact he ▸ hi j

theorem source_consistent (t : Bool) (d : LowDigits) (f : HighFields) (u : HighCol → Shared)
    (e : EarlyAdjust) (he : e.Valid) (hu : ∀ j, (u j).Valid j) (hf : ∀ i j k, |f i j k| ≤ 256) :
    Consistent t (source t d f u e) := by
  apply consistent_columns
  · apply col_cases <;> intro j <;> simp [earlyColumn, highColumn]
  · apply col_cases
    · intro j s
      rw [join_early, early_letters]
      exact early_common t d e he j s
    · intro j s
      rw [join_high, high_letters]
      exact high_common t f u j (hu j) s
  · apply col_cases
    · intro j i k
      simp only [join_early, earlyColumn]
      split
      · exact low_input_cell t j _
      · exact cell_zero _
    · intro j i k
      rw [join_high, high_scale]
      exact high_zero_cell (by simpa [abs_mul] using hf i j k)

end CalibrationInformation.Normal.Lower

module

public import CalibrationInformation.Normal.Lower.IntervalSpec
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring

/-! Write the adjustable BF16 inputs in units of 2⁻²¹. On the 52 repeated
rows and the single special row the resulting products are integral in units
of 2⁻⁴⁰. Their squared differences therefore count the desired loss ticks. -/

@[expose] public section

namespace CalibrationInformation.Normal.Lower.Early

open Finset

/-- Zero-code fields of one early column, in units of 2⁻²¹. -/
structure Inputs where
  bias : Fin 36 → ℤ
  drive : Fin 512 → ℤ
  extra : Fin 16 → ℤ

def zero : Inputs := ⟨fun _ ↦ 0, fun _ ↦ 0, fun _ ↦ 0⟩

def Inputs.Valid (x : Inputs) (j : EarlyCol) : Prop :=
  (∀ k, InCell (scaleClass (earlyCol j)) 0 (2*x.bias k)) ∧
  (∀ k, InCell (scaleClass (earlyCol j)) 0 (2*x.drive k)) ∧
   ∀ k, InCell (scaleClass (earlyCol j)) 0 (2*x.extra k)

theorem zero_valid (j : EarlyCol) : zero.Valid j := by
  simpa only [Inputs.Valid, zero, earlyZero, mul_zero] using earlyZero_valid j

def assemble (x : EarlyCol → Inputs) : EarlyAdjust where
  bias j k := 2*(x j).bias k
  drive j k := 2*(x j).drive k
  extra j k := 2*(x j).extra k

theorem assemble_valid {x : EarlyCol → Inputs} (h : ∀ j, (x j).Valid j) :
    (assemble x).Valid := h

def regularTarget (x : Inputs) : ℤ := 491520*(∑ k, x.drive k) + 53248*(∑ k, x.bias k)

def specialWeight (k : Fin 512) : ℤ := if k.val%2 = 0 then 528384 else -524288

def specialTarget (x : Inputs) : ℤ :=
  (∑ k, specialWeight k * x.drive k) + ∑ k, (offsetWeight k.val / 8) * x.extra k

/-- Sum of the initial targets on all repeated rows, in the same root units. -/
def initial (t : Bool) (d : LowDigits) (j : EarlyCol) : ℤ :=
  ∑ i, (48*917504+4*786432) * lowInput t j (d i (lane j))

/-- Change in the all-divide-by-eight loss on one column, now in units of 2⁻⁸⁰. -/
def ticks (t : Bool) (d : LowDigits) (j : EarlyCol) (x : Inputs) : ℤ :=
  (52*76)*regularTarget x^2 + 2*initial t d j*regularTarget x + specialTarget x^2

@[simp] theorem ticks_zero (t : Bool) (d : LowDigits) (j : EarlyCol) :
    ticks t d j zero = 0 := by simp [ticks, regularTarget, specialTarget, zero]

private theorem offset_factor : ∀ k : Fin 16, offsetWeight k.val = 8*(offsetWeight k.val/8) :=
  by decide +kernel

private theorem drive_factor (k : Fin 512) :
    (if k.val%2 = 0 then 4227072 else -4194304) = 8*specialWeight k := by
  unfold specialWeight
  split <;> decide

private theorem target_change (t : Bool) (d : LowDigits) (f : HighFields) (u : HighCol → Shared)
    (x : EarlyCol → Inputs) (i : Tile) (r : Row) (j : EarlyCol) :
    target (source t d f u (assemble x)) i r (earlyCol j) =
      target (source t d f u earlyZero) i r (earlyCol j) +
      16*(if regular r then regularTarget (x j) else if r.val = 13 then specialTarget (x j) else 0) := by
  simp only [source, target_pack, join_early, earlyColumn, assemble, earlyZero, mul_zero,
    sum_const_zero, add_zero, zero_add]
  by_cases hr : regular r = true
  · have h13 : r.val ≠ 13 := by intro h; simp [regular, h] at hr
    simp only [biasWeight, driveWeight, extraWeight, hr, h13, ↓reduceIte, zero_mul,
      sum_const_zero, add_zero, regularTarget, ← mul_assoc, ← mul_sum]
    ring
  · by_cases h13 : r.val = 13
    · simp [biasWeight, driveWeight, extraWeight, hr, h13, specialTarget, drive_factor]
      have e (k : Fin 16) : offsetWeight k.val * (2*(x j).extra k) =
          16*((offsetWeight k.val/8)*(x j).extra k) := by
        linear_combination 2*(x j).extra k * offset_factor k
      simp_rw [e, show ∀ k, 8*specialWeight k*(2*(x j).drive k) =
        16*(specialWeight k*(x j).drive k) by intro k; ring, ← mul_sum]
      ring
    · simp [biasWeight, driveWeight, extraWeight, hr, h13]

theorem unadjusted_special (t : Bool) (d : LowDigits) (f : HighFields) (u : HighCol → Shared)
    (i : Tile) (j : EarlyCol) :
    target (source t d f u earlyZero) i 13 (earlyCol j) - q false t 13 (earlyCol j) = 0 := by
  have hlo : ∀ k : Fin 18, wCommonAt 13 (10+k.val) = 0 := by decide +kernel
  have hp : ∀ k : Field, wPrivate 13 k = 0 := by decide +kernel
  simp [source, target_pack, earlyColumn, earlyZero, hlo, hp, offset_decoded_zero]

theorem unadjusted_regular (t : Bool) (d : LowDigits) (f : HighFields) (u : HighCol → Shared)
    (i : Tile) (r : Row) (hr : r = 11 ∨ r = 12) (j : EarlyCol) :
    target (source t d f u earlyZero) i r (earlyCol j) - q false t r (earlyCol j) =
      16*(if r = 11 then 917504 else 786432)*lowInput t j (d i (lane j)) := by
  have hlo : ∀ r : Row, (r = 11 ∨ r = 12) → ∀ k : Fin 18, wCommonAt r (10+k.val) = 0 :=
    by decide +kernel
  have hq : ∀ t r, (r = 11 ∨ r = 12) → ∀ j, q false t r (earlyCol j) = 0 := by decide +kernel
  simp only [source, target_pack, join_early, earlyColumn, earlyZero, mul_zero,
    sum_const_zero, zero_add, add_zero, hq t r hr, sub_zero, hlo r hr, zero_mul]
  rcases hr with rfl | rfl <;>
    norm_num [Fin.sum_univ_four, wPrivate] <;> ring

private def entry (t : Bool) (x : Batch) (i : Tile) (r : Row) (c : Col) : ℤ :=
  (target x i r c-q false t r c)^2

private theorem row_difference (t : Bool) (d : LowDigits) (f : HighFields) (u : HighCol → Shared)
    (x : EarlyCol → Inputs) (i : Tile) (j : EarlyCol) :
    let y := source t d f u (assemble x)
    let z := source t d f u earlyZero
    let m := regularTarget (x j)
    let s := specialTarget (x j)
    let p := (48*917504+4*786432)*lowInput t j (d i (lane j))
    (∑ r, (rowCopies i r : ℤ)*(entry t y i r (earlyCol j)-entry t z i r (earlyCol j))) =
      256*(52*m^2 + 2*p*m + if i = 0 then s^2 else 0) := by
  dsimp only
  let w (r : Row) := (rowCopies i r : ℤ) *
    (entry t (source t d f u (assemble x)) i r (earlyCol j) -
      entry t (source t d f u earlyZero) i r (earlyCol j))
  have hz (k : Fin 11) : w (k.castAdd 3) = 0 := by
    have hreg : regular (k.castAdd 3) = false := by simp [regular]
    have h13 : k.val ≠ 13 := by omega
    simp [w, entry, target_change, hreg, h13]
  have hreg (r : Row) (hr : r = 11 ∨ r = 12) : w r =
      (copies r : ℤ)*256*(regularTarget (x j)^2 +
      2*(if r = 11 then 917504 else 786432)*lowInput t j (d i (lane j))*regularTarget (x j)) := by
    have h : regular r = true := by rcases hr with rfl | rfl <;> decide
    have hm : rowCopies i r = copies r := by rcases hr with rfl | rfl <;> simp [rowCopies]
    simp only [w, entry, hm, target_change, h, ↓reduceIte]
    rw [add_sub_right_comm, unadjusted_regular t d f u i r hr j]
    ring
  have hsp : w 13 = 256*(if i = 0 then specialTarget (x j)^2 else 0) := by
    simp only [w, entry, target_change, show regular 13 = false by decide,
      show (13 : Row).val = 13 by decide, ↓reduceIte]
    rw [add_sub_right_comm, unadjusted_special t d f u i j]
    by_cases hi : i = 0 <;> simp [rowCopies, copies, hi]
    ring
  change (∑ r, w r) = _
  rw [Fin.sum_univ_add (a := 11) (b := 3) w]
  simp only [hz, sum_const_zero, zero_add, Fin.sum_univ_three]
  change w 11 + w 12 + w 13 = _
  rw [hreg 11 (Or.inl rfl), hreg 12 (Or.inr rfl), hsp]
  by_cases hi : i = 0 <;> norm_num [copies, hi] <;> ring

theorem baseline_assemble (t : Bool) (d : LowDigits) (f : HighFields) (u : HighCol → Shared)
    (x : EarlyCol → Inputs) :
    baseline t (source t d f u (assemble x)) =
      baseline t (source t d f u earlyZero) + 256*(∑ j, ticks t d j (x j)) := by
  let y := source t d f u (assemble x)
  let z := source t d f u earlyZero
  have high (i : Tile) (r : Row) (j : HighCol) :
      entry t y i r (highCol j) = entry t z i r (highCol j) := by
    simp only [entry, y, z, source, target_pack, join_high]
  have changeTile (i : Tile) : tileLoss false t y i - tileLoss false t z i =
      ∑ j, 256*(52*(regularTarget (x j))^2 +
        2*((48*917504+4*786432)*lowInput t j (d i (lane j)))*regularTarget (x j) +
        if i = 0 then (specialTarget (x j))^2 else 0) := by
    unfold tileLoss
    rw [← sum_sub_distrib]
    change (∑ r, ((rowCopies i r : ℤ)*(∑ c, entry t y i r c) -
      (rowCopies i r : ℤ)*(∑ c, entry t z i r c))) = _
    simp_rw [← mul_sub, ← sum_sub_distrib, sum_cols (fun c ↦ entry t y i _ c - entry t z i _ c),
      high, sub_self, sum_const_zero, add_zero, mul_sum]
    rw [sum_comm]
    exact sum_congr rfl (fun j _ ↦ row_difference t d f u x i j)
  change (∑ i, tileLoss false t y i) = (∑ i, tileLoss false t z i) + _
  rw [← sub_eq_iff_eq_add', ← sum_sub_distrib]
  simp_rw [changeTile]
  rw [sum_comm, mul_sum]
  apply sum_congr rfl
  intro j _
  rw [← mul_sum]
  apply congrArg (fun n : ℤ ↦ 256*n)
  simp only [sum_add_distrib, sum_const, card_univ, Fintype.card_fin, nsmul_eq_mul,
    sum_ite_eq', mem_univ, ↓reduceIte, ticks, initial]
  simp only [mul_sum, sum_mul]
  ring

end CalibrationInformation.Normal.Lower.Early

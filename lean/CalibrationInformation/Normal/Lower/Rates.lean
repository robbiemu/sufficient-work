module

public import CalibrationInformation.Normal.Lower.Prefix
public import CalibrationInformation.Normal.Bank.Products

/-! Linear gain coefficients in 2⁻⁸³ ticks. Combining the physical rows first
reduces the common part to the origin, the 36 equal bias weights, the 18
early addresses and the 512 equal gain coefficients on the drive prefix. -/

@[expose] public section

namespace CalibrationInformation.Normal.Lower

open Finset

def originRate (t : Bool) (c : Col) := commonCoeff t c (commonPos (.inl 0))

def biasRate (t : Bool) (c : Col) : ℤ :=
  ∑ r, (copies r : ℤ) * (2*diff t r c) * biasWeight r

def driveRate (t : Bool) (c : Col) : ℤ :=
  ∑ r, (copies r : ℤ) * (2*diff t r c) * (if regular r then 3932160 else 0)

def lowRate (t : Bool) (c : Col) (k : Fin 18) :=
  commonCoeff t c (commonPos (.inr (.inr (.inl k))))

private theorem at_anchor (t : Bool) (c : Col) : commonCoeff t c (commonPos (.inl 1)) = 0 := by
  norm_num [commonCoeff, wCommon, commonPos, anchorWeight]

private theorem at_bias (t : Bool) (c : Col) (k : Fin 36) :
    commonCoeff t c (commonPos (.inr (.inl k))) = biasRate t c := by
  simp [commonCoeff, wCommon, commonPos, biasRate, weight_bias]

private theorem at_drive (t : Bool) (c : Col) (k : Fin 512) :
    commonCoeff t c (commonPos (.inr (.inr (.inr (.inl k))))) = driveRate t c := by
  unfold commonCoeff driveRate
  apply sum_congr rfl
  intro r _
  simp only [wCommon, commonPos, weight_drive, driveWeight]
  by_cases h : r.val = 13
  · have hr : r = 13 := Fin.ext h
    simp [hr, diff, offset_decoded_zero]
  · split_ifs <;> simp_all

private theorem at_extra (t : Bool) (c : Col) (k : Fin 16) :
    commonCoeff t c (commonPos (.inr (.inr (.inr (.inr k))))) = 0 := by
  unfold commonCoeff
  apply sum_eq_zero
  intro r _
  simp only [wCommon, commonPos, weight_extra, extraWeight]
  split_ifs with h
  · have hr : r = 13 := Fin.ext h
    simp [hr, diff, offset_decoded_zero]
  · ring

def commonColumn (t : Bool) (c : Col) (v : Column) : ℤ :=
  originRate t c * v.origin + biasRate t c * (∑ k, v.bias k) +
    (∑ k, lowRate t c k * v.low k) + driveRate t c * ∑ k, v.drive k

def privateColumn (t : Bool) (c : Col) (v : Column) (i : Tile) : ℤ :=
  ∑ k, privateCoeff t c k * v.localField i k

theorem commonGain_pack (t : Bool) (v : Col → Column) :
    commonGain t (pack v) = ∑ c, commonColumn t c (v c) := by
  unfold commonGain
  apply sum_congr rfl
  intro c _
  rw [common_sum]
  simp only [pack, Column.raw_slot]
  norm_num [commonColumn, Column.atSlot, originRate, lowRate, at_anchor, at_bias, at_drive,
    at_extra, ← mul_sum]

theorem privateGain_pack (t : Bool) (v : Col → Column) (i : Tile) :
    privateGain t (pack v) i = ∑ c, privateColumn t c (v c) i := by
  simp [privateGain, privateColumn, pack]

def numerator (j : HighCol) : ℕ :=
  if j.val = 0 then 1 else if j.val = 1 then 32 else if j.val = 2 then 4096
  else if j.val < 7 then 4032 else 8128

def prefixStep (j : HighCol) : ℕ :=
  numerator j * 52 * 15 * (if j.val < 3 then 2^73 else 2^72)

def anchorStep (j : HighCol) : ℕ := numerator j * 52 * 7 * 2^67
def biasStep (j : HighCol) : ℕ := numerator j * 52 * 13 * 2^62
def privateStep (j : HighCol) (k : Field) : ℕ := numerator j * fieldWeight k * 2^69

def commonTicks (u : HighCol → Shared) : ℤ :=
  ∑ j, ((prefixStep j : ℤ)*(u j).length + (anchorStep j : ℤ)*(u j).anchor +
    (biasStep j : ℤ)*(∑ k, (u j).extras k))

def privateTicks (f : HighFields) (i : Tile) : ℤ :=
  ∑ j, ∑ k, (privateStep j k : ℤ)*f i j k

theorem early_rates : ∀ t j,
    biasRate t (earlyCol j) = 0 ∧ driveRate t (earlyCol j) = 0 := by decide +kernel

set_option maxHeartbeats 700000 in
theorem high_rates : ∀ t j,
    originRate t (highCol j)*1024 = 32*(anchorStep j : ℤ) ∧
    biasRate t (highCol j)*1024 = 32*(biasStep j : ℤ) ∧
    driveRate t (highCol j)*prefixUnit j = 32*(prefixStep j : ℤ) ∧
    ∀ k, privateCoeff t (highCol j) k * 1024 = 32*(privateStep j k : ℤ) := by decide +kernel

def earlySlope (t : Bool) (j : EarlyCol) : ℤ :=
  (privateCoeff t (earlyCol j) 0 + privateCoeff t (earlyCol j) 1)*lowMultiplier j

set_option maxHeartbeats 1000000 in
theorem low_rates : ∀ t l, (∑ j, if lane j = l then earlySlope t j else 0) = 32*128^l.val :=
  by decide +kernel

theorem commonTicks_eq (u : HighCol → Shared) :
    (commonTicks u : ℚ) = NormalBankCount.scale * dot a (fun j ↦ displacement (u j) j) := by
  have rates : ∀ j, (prefixStep j : ℚ) =
      (NormalBankCount.scale : ℚ)*a j*(if j.val < 3 then 15/256 else 15/512) ∧
      (anchorStep j : ℚ) = (NormalBankCount.scale : ℚ)*a j*(7/16384) ∧
      (biasStep j : ℚ) = (NormalBankCount.scale : ℚ)*a j*(13/524288) := by decide +kernel
  unfold commonTicks dot
  push_cast
  rw [mul_sum]
  apply sum_congr rfl
  intro j _
  rw [(rates j).1, (rates j).2.1, (rates j).2.2]
  unfold displacement
  ring

theorem privateTicks_eq (f : HighFields) (i : Tile) :
    (privateTicks f i : ℚ) = NormalBankCount.scale * dot a (privateMean f i) := by
  have rates : ∀ j k, (privateStep j k : ℚ) =
      (NormalBankCount.scale : ℚ)*a j*(fieldWeight k : ℚ)/(52*4096) := by decide +kernel
  unfold privateTicks dot privateMean
  push_cast
  rw [mul_sum]
  apply sum_congr rfl
  intro j _
  simp_rw [rates]
  calc
    _ = ∑ k, (((NormalBankCount.scale : ℚ)*a j)/(52*4096))*
        ((fieldWeight k : ℚ)*(f i j k : ℚ)) := by
      apply sum_congr rfl
      intro k _
      ring
    _ = _ := by rw [← mul_sum]; ring

end CalibrationInformation.Normal.Lower

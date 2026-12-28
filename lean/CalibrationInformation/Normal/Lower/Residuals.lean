module

public import CalibrationInformation.Normal.Lower.Regular
public import CalibrationInformation.Normal.Lower.Early.Products

/-! The repeated rows in columns 0 through 12 carry the signed low digits
even at zero common drive. The offset row in the high columns carries the
odd-prefix imbalance in addition to its weight anchor. -/

@[expose] public section

namespace CalibrationInformation.Normal.Lower

open Finset

def earlyBound (j : EarlyCol) : ℚ := if j.val < 12 then 7/4096 else 7/32

theorem early_regular_bound (t : Bool) (d : LowDigits) (f : HighFields) (u : HighCol → Shared)
    (i : Tile) (h : RegularRow) (j : EarlyCol) :
    |center t (source t d f u earlyZero) i (highRow h) (earlyCol j)| ≤ earlyBound j := by
  have hr : ∀ h, highRow h = 11 ∨ highRow h = 12 := by decide +kernel
  have q0 : ∀ b t h j, q b t (highRow h) (earlyCol j) = 0 := by decide +kernel
  have ht := Early.unadjusted_regular t d f u i (highRow h) (hr h) j
  rw [q0,sub_zero] at ht
  have bound : ∀ (t : Bool) (h : RegularRow) (j : EarlyCol) (digit : Fin 128),
      |((16*(if highRow h = 11 then 917504 else 786432)*lowInput t j digit : ℤ) : ℚ)/2^44| ≤ earlyBound j := by
    decide +kernel
  simpa only [center,ht,q0,Int.cast_zero,add_zero,zero_div,sub_zero] using
    bound t h j (d i (lane j))

theorem early_offset_zero (t : Bool) (d : LowDigits) (f : HighFields) (u : HighCol → Shared)
    (i : Tile) (j : EarlyCol) : center t (source t d f u earlyZero) i 13 (earlyCol j) = 0 := by
  have ht := Early.unadjusted_special t d f u i j
  rw [offset_decoded_zero,sub_zero] at ht
  simp [center,ht,offset_decoded_zero]

private theorem weighted_prefix (w : Fin 512 → ℤ) (n : ℕ) (z : ℤ) :
    (∑ k, w k*(if k.val<n then z else 0)) = prefixTotal w n*z := by
  simp [prefixTotal, sum_mul,mul_ite,ite_mul]

def offsetBase (j : HighCol) : ℚ :=
  ((prefixTotal offsetDrive (highCount (highCol j)) * (highCode (highCol j)*524288) : ℤ) : ℚ)/2^44

theorem offsetBase_bound : ∀ j, |offsetBase j| ≤ 32 := by decide +kernel

theorem offset_center (t : Bool) (d : LowDigits) (f : HighFields) (u : HighCol → Shared)
    (e : EarlyAdjust) (i : Tile) (j : HighCol) :
    center t (source t d f u e) i 13 (highCol j) = offsetBase j +
      ((sign t * (7340032*1024*(u j).anchor + (u j).length.sign*prefixUnit j*
        prefixTotal offsetDrive (u j).length.natAbs) : ℤ) : ℚ)/2^44 := by
  have terms : (∀ k, driveWeight 13 k = offsetDrive k) ∧
    (∀ k, wPrivate 13 k = 0) ∧ wPeak 13 = 7340032 ∧ biasWeight 13 = 0 := by decide +kernel
  have dif : (∑ k, offsetDrive k * (driveBase j k + sign t * prefixInput (u j) j k)) =
      prefixTotal offsetDrive (highCount (highCol j))*(highCode (highCol j)*524288) +
        sign t*((u j).length.sign*prefixUnit j)*prefixTotal offsetDrive (u j).length.natAbs := by
    have pulse (k : Fin 512) : sign t*prefixInput (u j) j k =
        if k.val < (u j).length.natAbs then sign t*((u j).length.sign*prefixUnit j) else 0 := by
      simp only [prefixInput,mul_ite,mul_zero]
    simp only [pulse,driveBase,mul_add,sum_add_distrib,weighted_prefix]
    ring
  simp only [center,source,target_pack,join_high,highColumn,terms.1,terms.2.1,terms.2.2.1,terms.2.2.2,
    zero_mul,mul_zero,sum_const_zero,add_zero,dif,offset_decoded_zero,Int.cast_zero,zero_div,sub_zero]
  unfold offsetBase
  push_cast
  ring

theorem offset_deviation (t : Bool) (d : LowDigits) (f : HighFields) (u : HighCol → Shared)
    (e : EarlyAdjust) (i : Tile) (j : HighCol) (hu : (u j).Valid j) :
    |center t (source t d f u e) i 13 (highCol j)-offsetBase j| ≤ 3/10 := by
  have hp := offset_prefix_bound (natAbs_le_of_abs_le hu.1)
  have hsign : ∀ z : ℤ, |z.sign| ≤ 1 := fun z ↦ by cases z <;> simp [Int.sign]; split <;> norm_num
  have hstep : ∀ j, |prefixUnit j| ≤ 262144 := by decide +kernel
  have h1 : |7340032*1024*(u j).anchor| ≤ (7340032*1024)*256 := by
    rw [abs_mul]
    norm_num
    linarith [hu.2.1]
  have h2 : |(u j).length.sign*prefixUnit j*prefixTotal offsetDrive (u j).length.natAbs| ≤
      (1*262144)*(3*2^22) := by
    rw [abs_mul,abs_mul]
    exact mul_le_mul (mul_le_mul (hsign _) (hstep _) (abs_nonneg _) (by decide))
      hp (abs_nonneg _) (by decide)
  have raw := (abs_add_le _ _).trans (add_le_add h1 h2)
  have rat : |((7340032*1024*(u j).anchor + (u j).length.sign*prefixUnit j*
      prefixTotal offsetDrive (u j).length.natAbs : ℤ) : ℚ)| ≤
        (7340032*1024)*256 + (1*262144)*(3*2^22) := by exact_mod_cast raw
  rw [offset_center,add_sub_cancel_left,abs_div,Int.cast_mul,abs_mul]
  have hs : |(sign t : ℚ)| = 1 := by exact_mod_cast abs_sign t
  rw [hs,one_mul]
  norm_num at rat ⊢
  linarith

end CalibrationInformation.Normal.Lower

module

public import CalibrationInformation.Normal.Lower.Center
public import CalibrationInformation.Normal.Lower.SharedGrid

/-! In columns 13 through 31 the repeat rows have the same common
displacement, but each of the two row patterns has its own private shift.
Averaging the private shifts uses the weights 90, 90, 76 and 91. -/

@[expose] public section

namespace CalibrationInformation.Normal.Lower

open Finset

def baseSum (j : HighCol) : ℤ :=
  (highCount (highCol j) : ℤ)*(highCode (highCol j)*524288)

theorem driveBase_sum (j : HighCol) : ∑ k, driveBase j k = baseSum j := by
  exact prefix_constant _ (show highCount (highCol j) ≤ 512 by
    revert j; decide +kernel)

theorem regular_coefficients (h : RegularRow) :
    wPeak (highRow h) = 7340032 ∧ biasWeight (highRow h) = 425984 ∧
    ∀ k, driveWeight (highRow h) k = 3932160 := by
  revert h
  decide +kernel

def rawPrivate (f : HighFields) (i : Tile) (h : RegularRow) (j : HighCol) : ℤ :=
  ∑ k, wPrivate (highRow h) k * f i j k

theorem regular_target (t : Bool) (d : LowDigits) (f : HighFields) (u : HighCol → Shared)
    (e : EarlyAdjust) (i : Tile) (h : RegularRow) (j : HighCol) (hu : (u j).Valid j) :
    target (source t d f u e) i (highRow h) (highCol j) =
      3932160*baseSum j + 425984*fixedBias t j + sign t *
      (7340032*1024*(u j).anchor + 425984*1024*(∑ k, (u j).extras k) +
        3932160*prefixUnit j*(u j).length + 1024*rawPrivate f i h j) := by
  have priv : (∑ k, wPrivate (highRow h) k * (sign t*f i j k*1024)) = sign t*1024*rawPrivate f i h j := by
    unfold rawPrivate
    rw [mul_sum]
    exact sum_congr rfl (fun k _ ↦ by ring)
  simp only [source,target_pack,join_high,highColumn,(regular_coefficients h).1,
    (regular_coefficients h).2.1,(regular_coefficients h).2.2,bias_sum t j (u j) hu,
    mul_zero,sum_const_zero,add_zero,←mul_sum]
  rw [sum_add_distrib,←mul_sum,sum_prefixInput _ _ hu.1,driveBase_sum,priv]
  ring

def rowFactor (h : RegularRow) (k : Field) : ℚ := (wPrivate (highRow h) k : ℚ)/(2^22*4096)
def rowPrivate (f : HighFields) (i : Tile) (h : RegularRow) (j : HighCol) : ℚ :=
  ∑ k, rowFactor h k * (f i j k : ℚ)

theorem rowPrivate_raw (f : HighFields) (i : Tile) (h : RegularRow) (j : HighCol) :
    rowPrivate f i h j * 2^44 = 1024*(rawPrivate f i h j : ℚ) := by
  unfold rawPrivate rowPrivate rowFactor
  push_cast
  rw [sum_mul,mul_sum]
  exact sum_congr rfl (fun k _ ↦ by ring)

theorem regular_center (t : Bool) (d : LowDigits) (f : HighFields) (u : HighCol → Shared)
    (e : EarlyAdjust) (i : Tile) (h : RegularRow) (j : HighCol) (hu : (u j).Valid j) :
    center t (source t d f u e) i (highRow h) (highCol j) =
      (sign t : ℚ)*(bias j + displacement (u j) j + rowPrivate f i h j) := by
  have ref : ∀ t h j, (q true t (highRow h) (highCol j) : ℚ) + q false t (highRow h) (highCol j) =
      2*3932160*(baseSum j : ℚ) := by decide +kernel
  have hb : ∀ t j, 425984*(fixedBias t j : ℚ) = 2^44*(sign t : ℚ)*bias j := by decide +kernel
  have hp : ∀ j, (3932160:ℚ)*prefixUnit j =
      2^44*(if j.val < 3 then 15/256 else 15/512) := by decide +kernel
  unfold center
  rw [regular_target t d f u e i h j hu,ref t h j]
  push_cast
  rw [hb, hp, ←rowPrivate_raw]
  unfold displacement
  ring

theorem rowPrivate_bound (f : HighFields) (hf : ∀ i j k, |f i j k| ≤ 256)
    (i : Tile) (h : RegularRow) (j : HighCol) : |rowPrivate f i h j| ≤ 27/64 := by
  have coeff : ∀ h k, 0 ≤ rowFactor h k := by decide +kernel
  have maxRow : ∀ h, (∑ k, rowFactor h k*256) ≤ 27/64 := by decide +kernel
  apply (abs_sum_le_sum_abs _ _).trans
  apply le_trans _ (maxRow h)
  apply sum_le_sum
  intro k _
  rw [abs_mul,abs_of_nonneg (coeff _ _)]
  apply mul_le_mul_of_nonneg_left _ (coeff _ _)
  exact_mod_cast hf i j k

theorem weight_sum : (∑ h, (weight h : ℚ)) = 52 := by decide +kernel

theorem rowPrivate_mean (f : HighFields) (i : Tile) (j : HighCol) :
    (∑ h, (weight h : ℚ)*rowPrivate f i h j) = 52*privateMean f i j := by
  have coeff : ∀ k, (∑ h, (weight h : ℚ)*rowFactor h k) = (fieldWeight k : ℚ)/4096 := by decide +kernel
  unfold rowPrivate privateMean
  simp only [mul_sum]
  rw [sum_comm]
  simp_rw [← mul_assoc, ← sum_mul, coeff]
  rw [show (52:ℚ)*((∑ k, (fieldWeight k : ℚ)*f i j k)/(52*4096)) =
    (∑ k, (fieldWeight k : ℚ)*f i j k)/4096 by ring]
  simp only [div_eq_mul_inv, sum_mul]
  exact sum_congr rfl (fun k _ ↦ by ring)

end CalibrationInformation.Normal.Lower

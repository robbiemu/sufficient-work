module

public import CalibrationInformation.Normal.Lower.Rates
import Mathlib.Tactic.LinearCombination

/-! The actual /8 minus /7 gain on each labelled tile. The coefficients of the
11 original digits add over columns sharing a lane, including the paired
columns with opposite private inputs. -/

@[expose] public section

namespace CalibrationInformation.Normal.Lower

open Finset

def fixedEarly (t : Bool) (j : EarlyCol) : ℤ :=
  ∑ k, lowRate t (earlyCol j) k * earlyDrive j k

def fixedBias (t : Bool) (j : HighCol) : ℤ :=
  if j.val < 3 then 0 else 36*(sign t*(127*524288))

def fixedHigh (t : Bool) (j : HighCol) : ℤ :=
  biasRate t (highCol j) * fixedBias t j + driveRate t (highCol j) * ∑ k, driveBase j k

def gainOrigin (t : Bool) : ℤ :=
  knownGain t + (∑ j, fixedEarly t j) + (∑ j, fixedHigh t j) +
    sign t * ∑ j, earlySlope t j * 128

theorem early_common_gain (t : Bool) (d : LowDigits) (e : EarlyAdjust) (j : EarlyCol) :
    commonColumn t (earlyCol j) (earlyColumn t d e j) = fixedEarly t j := by
  simp [commonColumn, earlyColumn, (early_rates t j).1, (early_rates t j).2, fixedEarly]

theorem early_private_gain (t : Bool) (d : LowDigits) (e : EarlyAdjust) (j : EarlyCol) (i : Tile) :
    privateColumn t (earlyCol j) (earlyColumn t d e j) i =
      sign t*(earlySlope t j * 128) + sign t*(earlySlope t j * ((d i (lane j)).val : ℤ)) := by
  norm_num [privateColumn, earlyColumn, Fin.sum_univ_four, lowInput, earlySlope]
  ring

theorem low_digit_sum (t : Bool) (d : LowDigits) (i : Tile) :
    (∑ j, earlySlope t j * ((d i (lane j)).val : ℤ)) = 32*(lowWord d i : ℤ) := by
  calc
    _ = ∑ j, ∑ l, (if lane j = l then earlySlope t j else 0) * ((d i l).val : ℤ) := by
      simp [ite_mul]
    _ = ∑ l, (32*128^l.val) * ((d i l).val : ℤ) := by
      rw [sum_comm]
      simp_rw [← sum_mul, low_rates]
    _ = _ := by
      unfold lowWord
      push_cast
      rw [mul_sum]
      apply sum_congr rfl
      intro l _
      ring

theorem bias_sum (t : Bool) (j : HighCol) (u : Shared) (hu : u.Valid j) :
    (∑ k, sign t * (if j.val < 3 then u.extras k * 1024 else 127*524288)) =
      fixedBias t j + (sign t * 1024)*(∑ k, u.extras k) := by
  by_cases h : j.val < 3
  · simp only [h, ↓reduceIte, fixedBias, zero_add, mul_sum]
    apply sum_congr rfl
    intro k _
    ring
  · simp [h, fixedBias, hu.2.2.2.2 (by omega)]

theorem high_common_gain (t : Bool) (f : HighFields) (u : HighCol → Shared) (j : HighCol)
    (hu : (u j).Valid j) :
    commonColumn t (highCol j) (highColumn t f u j) =
      fixedHigh t j + sign t*32*((prefixStep j : ℤ)*(u j).length +
        (anchorStep j : ℤ)*(u j).anchor + (biasStep j : ℤ)*(∑ k, (u j).extras k)) := by
  simp only [commonColumn, highColumn, bias_sum t j (u j) hu, mul_zero, sum_const_zero,
    add_zero, sum_add_distrib, ← mul_sum, sum_prefixInput (u j) j hu.1, fixedHigh]
  linear_combination
    (sign t * (u j).anchor) * (high_rates t j).1 +
    (sign t * (∑ k, (u j).extras k)) * (high_rates t j).2.1 +
    (sign t * (u j).length) * (high_rates t j).2.2.1

theorem high_private_gain (t : Bool) (f : HighFields) (u : HighCol → Shared) (j : HighCol)
    (i : Tile) :
    privateColumn t (highCol j) (highColumn t f u j) i =
      sign t*32*(∑ k, (privateStep j k : ℤ)*f i j k) := by
  unfold privateColumn
  rw [mul_sum]
  apply sum_congr rfl
  intro k _
  dsimp only [highColumn]
  linear_combination (sign t * f i j k) * (high_rates t j).2.2.2 k

/-- Every early adjustment leaves all gains fixed. The signed tick intercept
is independent of both the chosen tile and the source. -/
theorem source_gain (t : Bool) (d : LowDigits) (f : HighFields) (u : HighCol → Shared)
    (e : EarlyAdjust) (hu : ∀ j, (u j).Valid j) (i : Tile) :
    gain t (source t d f u e) i = gainOrigin t + sign t * 32 *
      ((lowWord d i : ℤ) + commonTicks u + privateTicks f i) := by
  rw [gain_decomposition]
  unfold source
  rw [commonGain_pack, privateGain_pack, sum_cols (fun c ↦ commonColumn t c _),
    sum_cols (fun c ↦ privateColumn t c _ i)]
  simp only [join_early, join_high, early_common_gain, high_common_gain t f u _ (hu _),
    early_private_gain, high_private_gain, sum_add_distrib, ← mul_sum, low_digit_sum]
  unfold gainOrigin commonTicks privateTicks
  rw [sum_add_distrib, sum_add_distrib]
  ring

end CalibrationInformation.Normal.Lower

module

public import CalibrationInformation.Normal.Upper.Selection
import Mathlib.Tactic.Ring

/-! Integer checks on the frozen affine laws. A lower bound on each entire
bin proves nonnegative mass even on words without a BF16 preimage. For the
sorted count, binomial coefficients use their falling-factorial formula. -/

@[expose] public section

namespace CalibrationInformation.Normal.Upper

open Finset

def leastMass (t : Bool) (b : Bin) : ℤ :=
  let l := allocation t b
  l.base + min (l.shift*left b) (l.shift*right b) +
    min 0 (l.digits*(76*(topDigit : ℤ))) + min 0 (l.smallest*(topDigit : ℤ))

private theorem min_product (a u v x : ℤ) (hl : u ≤ x) (hu : x ≤ v) :
    min (a*u) (a*v) ≤ a*x := by
  by_cases h : 0 ≤ a
  · exact (min_le_left ..).trans (mul_le_mul_of_nonneg_left hl h)
  · exact (min_le_right ..).trans (mul_le_mul_of_nonpos_left hu (le_of_lt (lt_of_not_ge h)))

theorem least_mass_le (t : Bool) (b : Bin) {s : ℕ} (hl : left b ≤ s) (hr : s ≤ right b)
    (w : Digits) : leastMass t b ≤ (allocation t b).atWord s w := by
  let l := allocation t b
  have h₁ := min_product l.shift _ _ _ (Int.ofNat_le.mpr hl) (Int.ofNat_le.mpr hr)
  have hd : digitSum w ≤ 76*topDigit := by
    calc
      _ ≤ ∑ _i : Tile, topDigit := sum_le_sum fun i _ ↦ Nat.le_of_lt_succ (w i).isLt
      _ = _ := by simp
  have h₂ := min_product l.digits 0 _ _ (Int.natCast_nonneg (digitSum w)) (Int.ofNat_le.mpr hd)
  have hm : digitMin w ≤ topDigit :=
    (inf'_le (fun i : Tile ↦ (w i).val) (mem_univ (0 : Tile))).trans (Nat.le_of_lt_succ (w 0).isLt)
  have h₃ := min_product l.smallest 0 _ _ (Int.natCast_nonneg (digitMin w)) (Int.ofNat_le.mpr hm)
  change l.base + _ + _ + _ ≤ l.base + _ + _ + _
  simp only [mul_zero,Nat.cast_mul,Nat.cast_ofNat] at h₂ h₃
  exact add_le_add (add_le_add (add_le_add le_rfl h₁) h₂) h₃

set_option maxRecDepth 16000 in
set_option maxHeartbeats 2000000 in
theorem full_tick_in_bins : ∀ t b, tick ≤ leastMass t b := by decide +kernel

theorem nonnegative_bins (t : Bool) (b : Bin) : 0 ≤ leastMass t b :=
  (show 0 ≤ tick by decide).trans (full_tick_in_bins t b)

def fastOrdered (useFace : Bool) (top : ℕ) : Moments :=
  let free := if useFace then 75 else 76
  let count := Nat.fast_choose (top+free) free
  ⟨count, free*top*count/2 + (if useFace then top*count else 0),
    if useFace then Nat.fast_choose (top+free) (free+1) else 0⟩

def moments (sorted useFace : Bool) : Moments :=
  if sorted then fastOrdered useFace topDigit else labelledMoments useFace topDigit

theorem moments_eq (sorted useFace : Bool) :
    moments sorted useFace = expectedMoments sorted useFace topDigit := by
  simp only [moments,expectedMoments,fastOrdered,orderedMoments,Nat.choose_eq_fast_choose]

def doubledMass (sorted t : Bool) : ℤ :=
  ∑ b, groupMass b (allocation t b) (moments sorted (face b))

def capacity (sorted t : Bool) : ℕ := ((doubledMass sorted t)/(2*tick)).toNat

set_option maxRecDepth 32000 in
set_option maxHeartbeats 2000000 in
theorem labelled_capacity : capacity false false * capacity false true ≤ 2^15928 := by
  decide +kernel

set_option maxRecDepth 32000 in
set_option maxHeartbeats 2000000 in
theorem value_capacity : capacity false false * capacity true true ≤ 2^15559 := by
  decide +kernel

set_option maxRecDepth 32000 in
set_option maxHeartbeats 2000000 in
theorem labelled_millionths :
    10^6 * (capacity false false * capacity false true) < 957120 * 2^15928 := by
  decide +kernel

set_option maxRecDepth 32000 in
set_option maxHeartbeats 2000000 in
theorem value_millionths :
    10^6 * (capacity false false * capacity true true) < 610393 * 2^15559 := by
  decide +kernel

end CalibrationInformation.Normal.Upper

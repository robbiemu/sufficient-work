module

public import Mathlib.Data.Rat.Floor
import Mathlib.Tactic.Linarith

/-! Exact rational reconstruction with symmetric signed INT4 codes, saturation,
and nearest-integer rounding with ties to even. -/

@[expose] public section

namespace WalshSigns.ExactReplay

/-- Mathlib rounds ties upward. When the upper neighbor at a half-integer is odd,
use the lower neighbor, which is even. -/
def roundEven (x : ℚ) : ℤ :=
  let r := round x
  if x = (r : ℚ) - 1 / 2 ∧ r % 2 = 1 then r - 1 else r

theorem roundEven_distance (x : ℚ) : |x - (roundEven x : ℚ)| = |x - (round x : ℚ)| := by
  dsimp only [roundEven]
  split
  · next h =>
      have heq : x - ((round x - 1 : ℤ) : ℚ) = -(x - (round x : ℚ)) := by
        push_cast
        linarith [h.1]
      rw [heq, abs_neg]
  · rfl

theorem roundEven_nearest (x : ℚ) (z : ℤ) : |x - (roundEven x : ℚ)| ≤ |x - (z : ℚ)| := by
  rw [roundEven_distance]
  exact round_le x z

/-- At an exact midpoint, the even member of the two neighboring codes is selected. -/
theorem roundEven_half (z : ℤ) : roundEven ((z : ℚ) + 1 / 2) =
    if z % 2 = 0 then z else z + 1 := by
  have hr : round ((z : ℚ) + 1 / 2) = z + 1 := by rw [round_intCast_add, one_div, round_two_inv]
  have hh : (z : ℚ) + 1 / 2 = ((z + 1 : ℤ) : ℚ) - 1 / 2 := by push_cast; ring
  dsimp only [roundEven]
  rw [hr]
  simp only [hh, true_and]
  split <;> split <;> omega

def int4Code (x : ℚ) : ℤ := max (-7) (min 7 (roundEven x))

theorem int4Code_range (x : ℚ) : -7 ≤ int4Code x ∧ int4Code x ≤ 7 := by
  unfold int4Code
  omega

/-- Saturating the rounded integer selects a nearest member of the finite code range. -/
theorem int4Code_nearest (x : ℚ) (z : ℤ) (hlo : -7 ≤ z) (hhi : z ≤ 7) :
    |x - (int4Code x : ℚ)| ≤ |x - (z : ℚ)| := by
  have hd : |x - (roundEven x : ℚ)| ≤ 1 / 2 := (roundEven_distance x).trans_le (abs_sub_round x)
  obtain ⟨hdlo, hdhi⟩ := abs_le.mp hd
  by_cases hl : roundEven x < -7
  · have hc : int4Code x = -7 := by unfold int4Code; omega
    have hr : (roundEven x : ℚ) ≤ -8 := by exact_mod_cast (show roundEven x ≤ -8 by omega)
    have hz : (-7 : ℚ) ≤ z := by exact_mod_cast hlo
    rw [hc, Int.cast_neg, Int.cast_ofNat, abs_of_nonpos (by linarith), abs_of_nonpos (by linarith)]
    linarith
  · by_cases hu : 7 < roundEven x
    · have hc : int4Code x = 7 := by unfold int4Code; omega
      have hr : (8 : ℚ) ≤ roundEven x := by exact_mod_cast (show 8 ≤ roundEven x by omega)
      have hz : (z : ℚ) ≤ 7 := by exact_mod_cast hhi
      rw [hc, Int.cast_ofNat, abs_of_nonneg (by linarith), abs_of_nonneg (by linarith)]
      linarith
    · have hc : int4Code x = roundEven x := by unfold int4Code; omega
      rw [hc]
      exact roundEven_nearest x z

def peak (y : List ℚ) : ℚ := (y.map abs).foldr max 0

def int4Step (clip : ℚ) (y : List ℚ) : ℚ := clip * peak y / 7

def squaredError (clip : ℚ) (y : List ℚ) : ℚ :=
  let step := int4Step clip y
  (y.map fun a => (step * (int4Code (a / step) : ℚ) - a) ^ 2).sum

end WalshSigns.ExactReplay

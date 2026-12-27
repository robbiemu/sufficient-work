module

public import CalibrationInformation.Normal.Lower.Lipschitz

/-! Subtract 58 times the gain direction from the private linear coefficient.
The gain equality bounds the removed term even when the canonical private
allocation changes at a path step. -/

@[expose] public section

namespace CalibrationInformation.Normal.Lower

open Finset

def residualLinear (z : Origin) : Vector := fun j ↦ linear z.shared j - 58*a j

theorem residual_norm (z : Origin) : (∑ j, |residualLinear z j|) ≤ 630 := by
  have cap : (∑ j, (|2*bias j-58*a j| + 2*actualLimit j)) ≤ 630 := by decide +kernel
  apply le_trans _ cap
  apply sum_le_sum
  intro j _
  change |2*(bias j+z.shared j)-58*a j| ≤ _
  rw [show 2*(bias j+z.shared j)-58*a j = 2*bias j-58*a j+2*z.shared j by ring]
  apply (abs_add_le _ _).trans
  rw [abs_mul,abs_of_pos (by norm_num : (0:ℚ)<2)]
  linarith [shared_bound z j]

theorem residual_eval (z : Origin) :
    |linearEval (residualLinear z) z| ≤ (27/64)*630 := by
  apply (abs_tileMean _ _ (fun i ↦ abs_dot _ _ (privateMean_bound z i))).trans
  exact mul_le_mul_of_nonneg_left (residual_norm z) (by norm_num)

theorem linear_split (z : Origin) : linearEval (linear z.shared) z =
    linearEval (residualLinear z) z + 58*linearEval a z := by
  unfold linearEval
  rw [←tileMean_mul, ←tileMean_add]
  congr 1
  funext i
  unfold dot residualLinear
  rw [mul_sum,←sum_add_distrib]
  exact sum_congr rfl (fun j _ ↦ by ring)

theorem lowWord_lt (d : LowDigits) (i : Tile) : lowWord d i < 2^77 := by
  calc
    _ ≤ ∑ j : Lane, 127*128^j.val := by
      apply sum_le_sum
      intro j _
      exact Nat.mul_le_mul_right _ (show (d i j).val ≤ 127 from Nat.le_of_lt_succ (d i j).isLt)
    _ < _ := by decide +kernel

private theorem ticks_change (t : Bool) (s : Shift) (x y : Origin)
    (hx : |commonTicks x.common - signedShift s| < (NormalBankCount.trim : ℤ))
    (hy : |commonTicks y.common - signedShift s| < (NormalBankCount.trim : ℤ))
    (hg : ∀ i, gain t (x.batch t) i = gain t (y.batch t) i) (i : Tile) :
    |privateTicks y.fields i - privateTicks x.fields i| ≤ 2*(NormalBankCount.trim : ℤ) + 2^77 := by
  have h := hg i
  simp only [Origin.batch,source_gain t _ _ _ _ x.validCommon,source_gain t _ _ _ _ y.validCommon] at h
  have k : sign t*32 ≠ 0 := by cases t <;> decide
  have price := mul_left_cancel₀ k (add_left_cancel h)
  have wx := lowWord_lt x.digits i
  have wy := lowWord_lt y.digits i
  rw [abs_lt] at hx hy
  rw [abs_le]
  omega

theorem gain_direction (t : Bool) {s : Shift} (x y : Origin) {v w : Vector}
    (hx : Rounded s v x.common) (hy : Rounded s w y.common)
    (hg : ∀ i, gain t (x.batch t) i = gain t (y.batch t) i) :
    |58*(linearEval a y-linearEval a x)| ≤ 1 := by
  unfold linearEval
  rw [←tileMean_sub, ←tileMean_mul]
  apply abs_tileMean
  intro i
  have raw := ticks_change t s x y hx.ticks hy.ticks hg i
  have cast : |(privateTicks y.fields i : ℚ) - privateTicks x.fields i| ≤
      (2:ℚ)*NormalBankCount.trim + 2^77 := by exact_mod_cast raw
  rw [privateTicks_eq,privateTicks_eq,←mul_sub,abs_mul,abs_of_pos (by decide +kernel : (0:ℚ)<NormalBankCount.scale)] at cast
  have m : (58:ℚ)*(2*NormalBankCount.trim+2^77) ≤ NormalBankCount.scale := by decide +kernel
  have p : (0:ℚ) < NormalBankCount.scale := by decide +kernel
  rw [abs_mul,abs_of_pos (by norm_num : (0:ℚ)<58)]
  apply (mul_le_mul_iff_right₀ p).mp
  rw [mul_one]
  calc
    _ = 58*((NormalBankCount.scale : ℚ)*|dot a (privateMean y.fields i)-dot a (privateMean x.fields i)|) := by ring
    _ ≤ _ := (mul_le_mul_of_nonneg_left cast (by norm_num : (0:ℚ) ≤ 58)).trans m

theorem energy_jump (t : Bool) {s : Shift} (x y : Origin) {v w : Vector}
    (hx : Rounded s v x.common) (hy : Rounded s w y.common)
    (hg : ∀ i, gain t (x.batch t) i = gain t (y.batch t) i)
    (hd : distance y.shared x.shared ≤ 1) : |energy t y - energy t x| ≤ 700 := by
  have q := quadratic_lipschitz y.shared x.shared (shared_bound y) (shared_bound x)
  have q' : |quadratic y.shared - quadratic x.shared| ≤ 150 := by linarith
  obtain ⟨q₁,q₂⟩ := abs_le.mp q'
  obtain ⟨p₁,p₂⟩ := abs_le.mp (gain_direction t x y hx hy hg)
  obtain ⟨u₁,u₂⟩ := abs_le.mp (residual_eval x)
  obtain ⟨v₁,v₂⟩ := abs_le.mp (residual_eval y)
  obtain ⟨x₁,x₂⟩ := squares_interval x
  obtain ⟨y₁,y₂⟩ := squares_interval y
  obtain ⟨r₁,r₂⟩ := abs_le.mp (remainder_difference t x y)
  unfold energy
  rw [linear_split x,linear_split y,abs_le]
  constructor <;> linarith

end CalibrationInformation.Normal.Lower

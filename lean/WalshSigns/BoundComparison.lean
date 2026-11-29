module

public import WalshSigns.MomentBounds
public import WalshSigns.LowerBound
public import Mathlib.Data.Nat.Log
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity

/-! # Comparing the uniform upper bound and the worst-case lower bound -/

public section

namespace WalshSigns

/-- For every width and positive bank size, the shared-sign upper bound is at
most twice the peak forced by the worst-case bank. -/
theorem upperBound_le_twice_lowerBound (k m : ℕ) (hm : 0 < m) :
    min (Real.sqrt (2 ^ k : ℝ)) (crestTemperature m (2 ^ k)) ≤
      2 * Real.sqrt ((min (2 ^ k) (k + 1 + Nat.log 2 m) : ℕ) : ℝ) := by
  by_cases h : 2 ^ k ≤ k + 1 + Nat.log 2 m
  · rw [min_eq_left h, Nat.cast_pow, Nat.cast_ofNat]
    exact (min_le_left _ _).trans (by linarith [Real.sqrt_nonneg ((2 : ℝ) ^ k)])
  · rw [min_eq_right (not_le.mp h).le]
    refine (min_le_right _ _).trans ?_
    have hm' : (0 : ℝ) < m := by exact_mod_cast hm
    have hmPow : (m : ℝ) ≤ 2 ^ (Nat.log 2 m + 1) := by
      exact_mod_cast (Nat.lt_pow_succ_log_self (b := 2) (by decide) m).le
    have hlogTwo : Real.log 2 ≤ 1 := by
      linarith [Real.log_le_sub_one_of_pos (show (0 : ℝ) < 2 by norm_num)]
    have hlogM : Real.log (m : ℝ) ≤ (Nat.log 2 m : ℝ) + 1 := by
      calc
        Real.log (m : ℝ) ≤ Real.log (2 ^ (Nat.log 2 m + 1)) := Real.log_le_log hm' hmPow
        _ = ((Nat.log 2 m : ℝ) + 1) * Real.log 2 := by rw [Real.log_pow]; push_cast; rfl
        _ ≤ _ := mul_le_of_le_one_right (by positivity) hlogTwo
    have hklog : (k : ℝ) * Real.log 2 ≤ k := mul_le_of_le_one_right (Nat.cast_nonneg _) hlogTwo
    have htemp : 0 ≤ crestTemperature m (2 ^ k) := (crestTemperature_pos hm (by positivity)).le
    apply (sq_le_sq₀ htemp (mul_nonneg (by norm_num) (Real.sqrt_nonneg _))).mp
    rw [crestTemperature_sq hm (by positivity), mul_pow, Real.sq_sqrt (Nat.cast_nonneg _),
      Nat.cast_pow, Nat.cast_ofNat, Real.log_mul (mul_ne_zero (by norm_num) hm'.ne') (by positivity),
      Real.log_mul (by norm_num) hm'.ne', Real.log_pow]
    push_cast
    linarith [Nat.cast_nonneg (α := ℝ) k, Nat.cast_nonneg (α := ℝ) (Nat.log 2 m)]

/-- A bank witnessing the factor-two comparison against every shared mask. -/
theorem worstCaseBank_forces_half_upperBound (k m : ℕ) (hm : 0 < m) :
    ∃ x : Fin m → Bits k → ℝ, ∀ s : Bits k → ZMod 2, ∃ (i : Fin m) (t : Bits k),
      min (Real.sqrt (2 ^ k : ℝ)) (crestTemperature m (2 ^ k)) ≤
        2 * |signedWalsh s (normalizedRow (x i)) t| := by
  obtain ⟨x, hx⟩ := worstCaseLowerBound k m hm
  refine ⟨x, fun s => ?_⟩
  obtain ⟨i, t, hit⟩ := hx s
  exact ⟨i, t, (upperBound_le_twice_lowerBound k m hm).trans
    (mul_le_mul_of_nonneg_left hit (by norm_num))⟩

end WalshSigns

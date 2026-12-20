module

public import WalshSigns.Scan.Parameters.Basic
import Mathlib.Analysis.Complex.ExponentialBounds
import Mathlib.Data.Nat.Log
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! # Grid denominator and search width

Integer powers in the upper bounds are convenient for the work schedule.
The lower bounds on the walk length and grid resolution still use the
manuscript's exact constants.
-/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Parameters

private theorem log_half {x : ℝ} (hx : 0 < x) : Real.log x ≤ x / 2 := by
  have h := Real.log_le_sub_one_of_pos (half_pos hx)
  rw [Real.log_div hx.ne' (by norm_num)] at h
  linarith only [h, Real.log_two_lt_d9]

variable {m d : ℕ} (hm : 0 < m) (hd : 0 < d)

include hm hd

theorem C_pos : 0 < C m d :=
  Nat.one_le_ceil_iff.mpr (mul_pos (lam_pos hm hd) (Real.exp_pos _))

theorem Dn_pos : 0 < Dn m d :=
  Nat.mul_pos (by decide) (pow_pos (L_pos hm hd) _)

theorem K_pos : 0 < K m d := by
  have hB : 0 < Bn m d := Nat.mul_pos (Nat.mul_pos (by decide) (C_pos hm hd)) (Dn_pos hm hd)
  exact Nat.mul_pos (Nat.mul_pos (by decide) (L_pos hm hd)) (pow_pos hB _)

theorem Bn_le : Bn m d ≤ 2 ^ 25 * L m d ^ 6 := by
  calc
    _ ≤ 2 * (82 * L m d) * (160000 * L m d ^ 5) :=
      Nat.mul_le_mul_right _ (Nat.mul_le_mul_left _ (C_le hm hd))
    _ = 26240000 * L m d ^ 6 := by ring
    _ ≤ _ := Nat.mul_le_mul_right _ (by norm_num)

theorem K_le : K m d ≤ 2 ^ 96 * L m d ^ 19 := by
  calc
    _ ≤ 1000000 * L m d * (2 ^ 25 * L m d ^ 6) ^ 3 :=
      Nat.mul_le_mul_left _ (Nat.pow_le_pow_left (Bn_le hm hd) _)
    _ = (1000000 * 2 ^ 75) * L m d ^ 19 := by ring
    _ ≤ _ := Nat.mul_le_mul_right _ (by norm_num)

theorem log_K_le : Real.log (K m d : ℝ) ≤ 32 * L m d := by
  have hL : 5 ≤ (L m d : ℝ) := by exact_mod_cast L_ge hm hd
  have hL' : 0 < (L m d : ℝ) := by exact_mod_cast L_pos hm hd
  have hu : Real.log (K m d : ℝ) ≤ Real.log (2 ^ 96 * (L m d : ℝ) ^ 19) :=
    Real.log_le_log (by exact_mod_cast K_pos hm hd) (by exact_mod_cast K_le hm hd)
  rw [Real.log_mul (by positivity) (by positivity), Real.log_pow, Real.log_pow,
    Nat.cast_ofNat, Nat.cast_ofNat] at hu
  linarith only [hu, hL, log_half hL', Real.log_two_lt_d9]

theorem valid : (params m d).Valid m d where
  L_pos := L_pos hm hd
  lam_pos := lam_pos hm hd
  lam_sq := lam_sq hm hd
  C_ge := Nat.le_ceil _
  D_ge := by
    change 1 ≤ (Dn m d : ℝ)
    exact_mod_cast Dn_pos hm hd
  K_ge := (K_eq m d).ge
  log_K := log_K_le hm hd
  log_d := log_d_le hm hd

theorem log_C_le : Real.log (C m d : ℝ) ≤ 32 * L m d := by
  have hp := valid hm hd
  have hCK : ((params m d).C : ℝ) ≤ (params m d).K := by
    linarith only [hp.C_pos, hp.twice_C_le, hp.K_large]
  exact (Real.log_le_log hp.C_pos hCK).trans hp.log_K

/-- In particular both integer tables and their common denominator have
a linear number of binary positions in `L`. -/
theorem R_le : (params m d).Q d * C m d * 2 ≤ 2 ^ (256 * L m d) := by
  have hc := C_pos hm hd
  have hk := K_pos hm hd
  have hL : 5 ≤ (L m d : ℝ) := by exact_mod_cast L_ge hm hd
  change d * K m d ^ 2 * C m d * 2 ≤ 2 ^ (256 * L m d)
  apply (Nat.cast_le (α := ℝ)).mp
  push_cast
  apply (Real.log_le_log_iff (by positivity) (by positivity)).mp
  rw [Real.log_mul (by positivity) (by positivity), Real.log_mul (by positivity) (by positivity),
    Real.log_mul (by positivity) (by positivity), Real.log_pow, Real.log_pow]
  push_cast
  have h₂ : (1 : ℝ) / 2 ≤ Real.log 2 := by linarith only [Real.log_two_gt_d9]
  linarith only [hL, log_d_le hm hd, log_K_le hm hd, log_C_le hm hd, Real.log_two_lt_d9,
    mul_le_mul_of_nonneg_left h₂ (Nat.cast_nonneg (α := ℝ) (L m d))]

theorem QC_log2_le : ((params m d).Q d * C m d).log2 + 1 ≤ 256 * L m d := by
  have hn := Nat.mul_pos ((valid hm hd).Q_pos hd) (C_pos hm hd)
  rw [Nat.log2_eq_log_two]
  exact Nat.log_lt_of_lt_pow hn.ne' (lt_of_lt_of_le (by omega) (R_le hm hd))

end WalshSigns.Scan.Parameters

module

public import WalshSigns.Scan.Outer.Parameters
public import Mathlib.Analysis.Real.Sqrt
public import Mathlib.Algebra.Order.Floor.Semiring
import Mathlib.Analysis.Complex.ExponentialBounds
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! # Problem size and the walk parameters

The input has `m` vectors and `d` coordinates. The logarithmic scale uses
the full count of signed constraints. The temperature uses the desired
peak threshold. Integer formulas avoid rounding the already integral
values of the cap, the estimator bound, and the grid denominator.
-/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Parameters

def L (m d : ℕ) : ℕ := ⌈Real.log (64 * (2 * (m : ℝ) * d))⌉₊

def lam (m d : ℕ) : ℝ := Real.sqrt (2 * Real.log (4 * (m : ℝ) * d))

def C (m d : ℕ) : ℕ := ⌈lam m d * Real.exp 4⌉₊

def Dn (m d : ℕ) : ℕ := 160000 * L m d ^ 5

def Bn (m d : ℕ) : ℕ := 2 * C m d * Dn m d

def K (m d : ℕ) : ℕ := 1000000 * L m d * Bn m d ^ 3

def params (m d : ℕ) : Outer.Params := ⟨L m d, C m d, K m d, lam m d, Dn m d⟩

theorem D_eta (m d : ℕ) :
    (params m d).D = 16 * (L m d : ℝ) / (1 / (10000 * (L m d : ℝ) ^ 4)) := by
  change (Dn m d : ℝ) = _
  rw [Dn, one_div, div_inv_eq_mul]
  push_cast
  ring

theorem B_eq (m d : ℕ) : (params m d).B = (Bn m d : ℝ) := by
  simp only [Outer.Params.B, params, Bn, Nat.cast_mul, Nat.cast_ofNat]

theorem K_eq (m d : ℕ) :
    (K m d : ℝ) = 1000000 * (L m d : ℝ) * (params m d).B ^ 3 := by
  rw [B_eq, K]
  push_cast
  rfl

theorem K_ceil (m d : ℕ) :
    K m d = ⌈1000000 * (L m d : ℝ) * (params m d).B ^ 3⌉₊ := by
  rw [← K_eq, Nat.ceil_natCast]

private theorem exp_four_le : Real.exp 4 ≤ 81 := by
  calc
    _ = Real.exp 1 ^ 4 := by rw [← Real.exp_nat_mul]; norm_num
    _ ≤ (3 : ℝ) ^ 4 := pow_le_pow_left₀ (Real.exp_pos _).le Real.exp_one_lt_three.le _
    _ = _ := by norm_num

variable {m d : ℕ} (hm : 0 < m) (hd : 0 < d)

include hm hd

theorem md_one : 1 ≤ (m : ℝ) * d := by exact_mod_cast Nat.mul_pos hm hd

theorem log_size : 4 < Real.log (64 * (2 * (m : ℝ) * d)) := by
  rw [Real.lt_log_iff_exp_lt (by positivity)]
  linarith only [md_one hm hd, exp_four_le]

theorem L_ge : 5 ≤ L m d := by
  change 4 + 1 ≤ ⌈_⌉₊
  rw [Nat.add_one_le_ceil_iff, Nat.cast_ofNat]
  exact log_size hm hd

theorem L_pos : 0 < L m d := lt_of_lt_of_le (by decide) (L_ge hm hd)

theorem exp_L_ge : 128 * (m : ℝ) * d ≤ Real.exp (L m d) := by
  rw [show 128 * (m : ℝ) * d = 64 * (2 * (m : ℝ) * d) by ring,
    ← Real.log_le_iff_le_exp (by positivity)]
  exact Nat.le_ceil _

omit hd in
theorem d_le_md : (d : ℝ) ≤ (m : ℝ) * d := by
  exact_mod_cast Nat.le_mul_of_pos_left d hm

theorem log_d_le : Real.log (d : ℝ) ≤ L m d := by
  rw [Real.log_le_iff_le_exp (by positivity)]
  linarith only [d_le_md (d := d) hm, md_one hm hd, exp_L_ge hm hd]

theorem rough_rows_le_exp_L : 2 * (d : ℝ) + 4 * (m : ℝ) * d ≤ Real.exp (L m d) := by
  linarith only [d_le_md (d := d) hm, md_one hm hd, exp_L_ge hm hd]

theorem rows_le_exp_L : 2 * (d : ℝ) + 2 * (m : ℝ) * d ≤ Real.exp (L m d) := by
  linarith only [rough_rows_le_exp_L hm hd, md_one hm hd]

theorem lam_pos : 0 < lam m d := by
  apply Real.sqrt_pos.mpr
  exact mul_pos (by norm_num) (Real.log_pos (by linarith only [md_one hm hd]))

theorem lam_sq : lam m d ^ 2 = 2 * Real.log (4 * (m : ℝ) * d) :=
  Real.sq_sqrt (Real.sqrt_pos.mp (lam_pos hm hd)).le

theorem lam_le : lam m d ≤ (L m d : ℝ) := by
  have hL : 5 ≤ (L m d : ℝ) := by exact_mod_cast L_ge hm hd
  have hlog : Real.log (4 * (m : ℝ) * d) ≤ L m d := by
    rw [Real.log_le_iff_le_exp (by positivity)]
    linarith only [exp_L_ge hm hd, md_one hm hd]
  nlinarith only [hL, hlog, lam_sq hm hd]

theorem C_le : C m d ≤ 82 * L m d := by
  rw [C, Nat.ceil_le, Nat.cast_mul, Nat.cast_ofNat]
  have h := mul_le_mul (lam_le hm hd) exp_four_le (Real.exp_pos _).le (Nat.cast_nonneg _)
  linarith only [h, Nat.cast_nonneg (α := ℝ) (L m d)]

/-- Relate polynomial bounds in `L` to the logarithm in the complexity statement. -/
theorem L_le_log : (L m d : ℝ) ≤ 8 * Real.log (4 * (m : ℝ) * d) := by
  have hlo : 1 ≤ Real.log (4 * (m : ℝ) * d) := by
    rw [Real.le_log_iff_exp_le (by positivity)]
    linarith only [Real.exp_one_lt_three, md_one hm hd]
  have hup : (L m d : ℝ) < Real.log (64 * (2 * (m : ℝ) * d)) + 1 :=
    Nat.ceil_lt_add_one (by linarith only [log_size hm hd])
  rw [show 64 * (2 * (m : ℝ) * d) = 2 ^ 5 * (4 * (m : ℝ) * d) by ring,
    Real.log_mul (by positivity) (by positivity), Real.log_pow, Nat.cast_ofNat] at hup
  linarith only [hlo, hup, Real.log_two_lt_d9]

end WalshSigns.Scan.Parameters

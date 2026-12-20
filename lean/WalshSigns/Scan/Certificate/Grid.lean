module

public import WalshSigns.Scan.Normalize
public import WalshSigns.Scan.Parameters.Compute
public import WalshSigns.Scan.Setup
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! # A separate grid for the certificate

The unit bank is rounded one last time on a coarser grid. The strict margin
is large enough to pay twice the largest possible error of a signed sum.
-/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Certificate

open Parameters (L lam)

def target (m d : ℕ) : ℝ := 32 * (d : ℝ) * (1 + lam m d)

/-- Both ceilings are implemented by comparison searches. The scalar
allowance covers the formulas for the temperature, fuel and target. -/
def denominator (m d : ℕ) : Outer.Search.Result ℕ :=
  let l := Parameters.ceilL m d
  let q := Outer.Search.ceil (32 * d * (1 + l.value)) (target m d)
  ⟨q.value, l.work + q.work + 16⟩

def R (m d : ℕ) : ℕ := (denominator m d).value

def error (m d : ℕ) : ℝ := (d : ℝ) / R m d

private theorem log_four_thirds : (1 : ℝ) / 4 ≤ Real.log (4 / 3) := by
  have h := Real.log_le_sub_one_of_pos (by norm_num : (0 : ℝ) < (4 / 3)⁻¹)
  rw [Real.log_inv] at h
  linarith only [h]

variable {m d : ℕ} (hm : 0 < m) (hd : 0 < d)

include hm hd

theorem target_pos : 0 < target m d := by
  have h := Parameters.lam_pos hm hd
  unfold target
  positivity

theorem target_le : target m d ≤ ((32 * d * (1 + L m d) : ℕ) : ℝ) := by
  unfold target
  push_cast
  exact mul_le_mul_of_nonneg_left (add_le_add_right (Parameters.lam_le hm hd) _) (by positivity)

theorem R_eq : R m d = ⌈32 * (d : ℝ) * (1 + lam m d)⌉₊ := by
  simp only [R, denominator, (Parameters.ceilL_spec hm hd).1]
  exact (Outer.Search.ceil_spec (target_pos hm hd).le
    (Outer.Search.fuel (target_le hm hd))).1

theorem R_ge : 32 * (d : ℝ) * (1 + lam m d) ≤ R m d := by
  rw [R_eq hm hd]
  exact Nat.le_ceil _

theorem R_pos : 0 < R m d := by
  rw [R_eq hm hd]
  exact Nat.one_le_ceil_iff.mpr (target_pos hm hd)

theorem R_small : R m d ≤ 2 ^ (4 * L m d) := by
  have hl : 32 ≤ 2 ^ L m d :=
    Nat.pow_le_pow_right (by decide : 0 < 2) (Parameters.L_ge hm hd)
  have hd' : d ≤ 2 ^ (2 * L m d) :=
    (Nat.le_mul_of_pos_left d (by positivity : 0 < 128 * m)).trans (Setup.dimensions hm hd)
  have h₁ : 1 + L m d ≤ 2 ^ L m d := by
    rw [add_comm]
    exact Nat.lt_two_pow_self
  calc
    _ ≤ 32 * d * (1 + L m d) := by rw [R_eq hm hd]; exact Nat.ceil_le.mpr (target_le hm hd)
    _ ≤ 2 ^ L m d * 2 ^ (2 * L m d) * 2 ^ L m d := Nat.mul_le_mul (Nat.mul_le_mul hl hd') h₁
    _ = _ := by rw [← pow_add, ← pow_add]; congr 1; omega

theorem R_lt : R m d < 2 ^ (5 * L m d) :=
  (R_small hm hd).trans_lt (Nat.pow_lt_pow_right (by decide)
    (Nat.mul_lt_mul_of_pos_right (by decide) (Parameters.L_pos hm hd)))

theorem R_le : R m d ≤ 2 ^ Setup.precision m d :=
  (R_small hm hd).trans (Nat.pow_le_pow_right (by decide) (by
    unfold Setup.precision Setup.inputBits
    omega))

theorem denominator_work : (denominator m d).work ≤ 256 * (L m d + 1) := by
  have hx : target m d < 2 ^ (5 * L m d) :=
    (R_ge hm hd).trans_lt (by exact_mod_cast R_lt hm hd)
  have h₁ := (Parameters.ceilL_spec hm hd).2
  have h₂ := Outer.Search.ceil_work (32 * d * (1 + L m d)) hx
  simp only [denominator, (Parameters.ceilL_spec hm hd).1]
  omega

theorem twice_error : 2 * error m d < Real.log (4 / 3) / lam m d := by
  have hR : 0 < (R m d : ℝ) := by exact_mod_cast R_pos hm hd
  have hl := Parameters.lam_pos hm hd
  calc
    _ ≤ 1 / (16 * (1 + lam m d)) := by
      rw [error, ← mul_div_assoc, div_le_div_iff₀ hR (by positivity)]
      linarith only [R_ge hm hd]
    _ < _ := by
      rw [div_lt_div_iff₀ (by positivity) hl]
      linarith only [mul_le_mul_of_nonneg_right log_four_thirds
        (by positivity : 0 ≤ 16 * (1 + lam m d)), hl]

end WalshSigns.Scan.Certificate

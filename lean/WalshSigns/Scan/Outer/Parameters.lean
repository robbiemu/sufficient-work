module

public import WalshSigns.Scan.Outer.Interface
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! # Constants of the outer walk

The growth of the total potential over all steps is small. Meanwhile the
coefficient of a single live grid gap grows beyond the potential bound.
-/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Outer.Params

def growth (p : Params) : ℝ := 12 * p.h ^ 3 * p.B ^ 3
def scale (p : Params) : ℝ := 1 / (1 - p.h ^ 2)

namespace Valid

variable {p : Params} {m d : ℕ} (hp : p.Valid m d)

include hp

theorem C_pos : 0 < (p.C : ℝ) := (mul_pos hp.lam_pos (Real.exp_pos _)).trans_le hp.C_ge

theorem C_one : 1 ≤ (p.C : ℝ) := by
  have h : 0 < p.C := by exact_mod_cast hp.C_pos
  exact_mod_cast h

theorem twice_C_le : 2 * p.C ≤ p.B :=
  le_mul_of_one_le_right (by positivity) hp.D_ge

theorem B_ge : 2 ≤ p.B := by linarith only [hp.C_one, hp.twice_C_le]

theorem B_pos : 0 < p.B := by linarith only [hp.B_ge]

theorem B_cube : p.B ≤ p.B ^ 3 := by
  simpa only [pow_one] using
    pow_le_pow_right₀ (by linarith only [hp.B_ge] : 1 ≤ p.B) (show (1 : ℕ) ≤ 3 by decide)

theorem K_large : 10 * p.B ≤ p.K := by
  have hL : 1 ≤ (p.L : ℝ) := by exact_mod_cast hp.L_pos
  exact (mul_le_mul (by linarith only [hL] : 10 ≤ 1000000 * (p.L : ℝ))
    hp.B_cube hp.B_pos.le (by positivity)).trans hp.K_ge

theorem K_pos : 0 < p.K := by
  have : 0 < (p.K : ℝ) := by linarith only [hp.K_large, hp.B_pos]
  exact_mod_cast this

theorem h_pos : 0 < p.h := one_div_pos.mpr (by exact_mod_cast hp.K_pos)

theorem small : p.h * p.B ≤ 1 / 10 := by
  have hK : 0 < (p.K : ℝ) := by exact_mod_cast hp.K_pos
  rw [h, div_mul_eq_mul_div, div_le_iff₀ hK]
  linarith only [hp.K_large]

theorem h_le : p.h ≤ 1 / 10 :=
  (le_mul_of_one_le_right hp.h_pos.le (by linarith only [hp.B_ge] : 1 ≤ p.B)).trans hp.small

theorem h_sq : p.h ^ 2 < 1 := by nlinarith only [hp.h_le, hp.h_pos]

theorem scale_pos : 0 < p.scale := one_div_pos.mpr (sub_pos.mpr hp.h_sq)

theorem Q_pos (hd : 0 < d) : 0 < p.Q d := Nat.mul_pos hd (pow_pos hp.K_pos _)

theorem R_pos (hd : 0 < d) : 0 < p.R d :=
  Nat.mul_pos (Nat.mul_pos (by decide) (hp.Q_pos hd)) (by exact_mod_cast hp.C_pos)

theorem grid_error (hd : 0 < d) : (d : ℝ) * (1 / (p.Q d : ℝ)) = p.h ^ 2 := by
  have hK := hp.K_pos
  unfold Q h
  push_cast
  field_simp

theorem growth_pos : 0 < p.growth :=
  mul_pos (mul_pos (by norm_num) (pow_pos hp.h_pos _)) (pow_pos hp.B_pos _)

theorem growth_budget : (p.T : ℝ) * p.growth ≤ 128 * 12 / 1000000 := by
  have hK : 0 < (p.K : ℝ) := by exact_mod_cast hp.K_pos
  calc
    _ = (128 * 12 * (p.L : ℝ) * p.B ^ 3) / p.K := by
      unfold T growth h
      push_cast
      field_simp
    _ ≤ _ := (div_le_iff₀ hK).mpr (by linarith only [hp.K_ge])

/-- The potential starts at `11 / 10` and stays below `3 / 2` at the final step. -/
theorem growth_limit : (1 + p.growth) ^ p.T * (11 / 10) < 3 / 2 := by
  have h := hp.growth_pos
  have hexp : (1 + p.growth) ^ p.T ≤ Real.exp (128 * 12 / 1000000) := by
    refine le_trans ?_ (Real.exp_le_exp.mpr hp.growth_budget)
    rw [Real.exp_nat_mul]
    exact pow_le_pow_left₀ (by positivity) (by rw [add_comm]; exact Real.add_one_le_exp _) _
  have he := Real.exp_bound_div_one_sub_of_interval
    (by norm_num : (0 : ℝ) ≤ 128 * 12 / 1000000) (by norm_num)
  linarith only [hexp, he]

theorem scale_lower : Real.exp (128 * p.L) ≤ p.scale ^ p.T := by
  have hK := hp.K_pos
  have htime : (p.T : ℝ) * p.h ^ 2 = 128 * p.L := by
    unfold T h
    push_cast
    field_simp
  rw [← htime, Real.exp_nat_mul]
  exact pow_le_pow_left₀ (Real.exp_pos _).le
    (Real.exp_bound_div_one_sub_of_interval (sq_nonneg _) hp.h_sq) _

theorem gap_limit (hd : 0 < d) : 3 / 2 < p.scale ^ p.T / (10 * d) * p.h := by
  have hd' : 0 < (d : ℝ) := by exact_mod_cast hd
  have hK : 0 < (p.K : ℝ) := by exact_mod_cast hp.K_pos
  have hL : 1 ≤ (p.L : ℝ) := by exact_mod_cast hp.L_pos
  have hterm : 15 * d * (p.K : ℝ) < p.scale ^ p.T := by
    calc
      _ < Real.exp 15 * d * (p.K : ℝ) := by
        exact mul_lt_mul_of_pos_right
          (mul_lt_mul_of_pos_right (by linarith only [Real.add_one_le_exp 15]) hd') hK
      _ = Real.exp (15 + Real.log (d : ℝ) + Real.log (p.K : ℝ)) := by
        rw [Real.exp_add, Real.exp_add, Real.exp_log hd', Real.exp_log hK]
      _ ≤ Real.exp (128 * p.L) :=
        Real.exp_le_exp.mpr (by linarith only [hL, hp.log_d, hp.log_K])
      _ ≤ _ := hp.scale_lower
  unfold h
  field_simp
  linarith only [hterm]

end Valid
end WalshSigns.Scan.Outer.Params

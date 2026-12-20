module

public import WalshSigns.Scan.Outer.Interface
public import Mathlib.Algebra.Order.Floor.Semiring
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith

/-! Signed integer numerators are obtained by truncating magnitudes. The bounds
give the search interval, show that truncation cannot increase the energy, and
control the error of every signed sum. -/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Outer

open CappedEnergy

def truncate (x : ℝ) : ℤ := if x < 0 then -(⌊|x|⌋₊ : ℤ) else ⌊|x|⌋₊

def numerator (Q : ℕ) (x : ℝ) : ℤ := truncate (Q * x)

def rounded (Q : ℕ) (x : ℝ) : ℝ := (numerator Q x : ℝ) / Q

theorem truncate_le (x : ℝ) : |(truncate x : ℝ)| ≤ |x| := by
  unfold truncate
  split <;> simpa only [Int.cast_neg, abs_neg, Int.cast_natCast,
    abs_of_nonneg (Nat.cast_nonneg (α := ℝ) _)] using Nat.floor_le (abs_nonneg x)

theorem truncate_error (x : ℝ) : |x - (truncate x : ℝ)| ≤ 1 := by
  have hlo := Nat.floor_le (abs_nonneg x)
  have hhi := Nat.lt_floor_add_one |x|
  unfold truncate
  split
  next hx =>
    rw [Int.cast_neg, Int.cast_natCast]
    rw [abs_of_neg hx] at hlo hhi ⊢
    exact abs_le.mpr ⟨by linarith, by linarith⟩
  next hx =>
    rw [Int.cast_natCast]
    rw [abs_of_nonneg (le_of_not_gt hx)] at hlo hhi ⊢
    exact abs_le.mpr ⟨by linarith, by linarith⟩

theorem numerator_le {Q C : ℕ} {x : ℝ} (hx : |x| ≤ (C : ℝ)) :
    |numerator Q x| ≤ ((Q * C : ℕ) : ℤ) := by
  have h : |(numerator Q x : ℝ)| ≤ (Q : ℝ) * C := by
    refine (truncate_le _).trans ?_
    rw [abs_mul, abs_of_nonneg (Nat.cast_nonneg Q)]
    exact mul_le_mul_of_nonneg_left hx (Nat.cast_nonneg Q)
  exact_mod_cast h

theorem rounded_le {Q : ℕ} (hQ : 0 < Q) (x : ℝ) : |rounded Q x| ≤ |x| := by
  have hQ' : 0 < (Q : ℝ) := by exact_mod_cast hQ
  rw [rounded, abs_div, abs_of_pos hQ', div_le_iff₀ hQ']
  refine (truncate_le _).trans ?_
  rw [abs_mul, abs_of_pos hQ', mul_comm]

theorem rounded_error {Q : ℕ} (hQ : 0 < Q) (x : ℝ) : |x - rounded Q x| ≤ 1 / (Q : ℝ) := by
  have hQ' : 0 < (Q : ℝ) := by exact_mod_cast hQ
  rw [show x - rounded Q x = (Q * x - (numerator Q x : ℝ)) / Q by
    rw [rounded, sub_div, mul_div_cancel_left₀ _ hQ'.ne']]
  rw [abs_div, abs_of_pos hQ', div_le_div_iff_of_pos_right hQ']
  exact truncate_error _

theorem total_error {d Q : ℕ} (hQ : 0 < Q) (x s : Fin d → ℝ) (hs : ∀ j, IsSign (s j)) :
    |total x s - total (fun j => rounded Q (x j)) s| ≤ (d : ℝ) * (1 / (Q : ℝ)) := by
  unfold total
  rw [← Finset.sum_sub_distrib]
  refine (Finset.abs_sum_le_sum_abs _ _).trans ?_
  calc
    _ ≤ ∑ _j : Fin d, 1 / (Q : ℝ) := by
      refine Finset.sum_le_sum fun j _ => ?_
      rw [← sub_mul, mul_comm, (hs j).abs_mul]
      exact rounded_error hQ _
    _ = _ := by simp

end WalshSigns.Scan.Outer

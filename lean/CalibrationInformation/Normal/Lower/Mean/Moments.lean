module

public import CalibrationInformation.Normal.Lower.Parameters
public import Mathlib.Algebra.BigOperators.Fin
public import Mathlib.Algebra.BigOperators.Field
public import Mathlib.Algebra.Order.Field.Basic
public import Mathlib.Algebra.Order.Ring.Abs
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-! Finite moments of the half-open grid 0/n, …, (n−1)/n. The affine
endpoints interpolate at these fractions. Squaring the interpolation retains
the coordinate variance, including the exact correction for the missing
right boundary. -/

@[expose] public section

namespace CalibrationInformation.Normal.Lower.Mean

open Finset

def mix (u v : Vector) (t : ℚ) : Vector := fun j ↦ (1-t)*u j + t*v j

def fraction {n : ℕ} (k : Fin n) : ℚ := (k.val : ℚ) / n

def meanFraction (n : ℕ) : ℚ := ((n : ℚ)-1) / (2*n)

def variance (n : ℕ) : ℚ := ((n : ℚ)^2-1) / (12*(n : ℚ)^2)

private theorem sum_indices (n : ℕ) :
    (∑ k : Fin n, (k.val : ℚ)) = n*((n : ℚ)-1)/2 := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [Fin.sum_univ_castSucc]
    simp only [Fin.val_castSucc, Fin.val_last, ih, Nat.cast_succ]
    ring

private theorem sum_indices_sq (n : ℕ) :
    (∑ k : Fin n, (k.val : ℚ)^2) = n*((n : ℚ)-1)*(2*n-1)/6 := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [Fin.sum_univ_castSucc]
    simp only [Fin.val_castSucc, Fin.val_last, ih, Nat.cast_succ]
    ring

private theorem sum_fraction (n : ℕ) (hn : 0 < n) :
    (∑ k : Fin n, fraction k) = n*meanFraction n := by
  have hn' : (n : ℚ) ≠ 0 := by exact_mod_cast hn.ne'
  unfold fraction meanFraction
  rw [← sum_div, sum_indices]
  field_simp

private theorem sum_fraction_sq (n : ℕ) (hn : 0 < n) :
    (∑ k : Fin n, (fraction k)^2) = n*((meanFraction n)^2 + variance n) := by
  have hn' : (n : ℚ) ≠ 0 := by exact_mod_cast hn.ne'
  simp only [fraction, div_pow, ← sum_div, sum_indices_sq, meanFraction, variance]
  field_simp
  ring

theorem fraction_range {n : ℕ} (k : Fin n) : 0 ≤ fraction k ∧ fraction k ≤ 1 := by
  have hn : (0 : ℚ) < n := by exact_mod_cast Nat.zero_lt_of_lt k.isLt
  refine ⟨div_nonneg k.val.cast_nonneg hn.le, (div_le_one hn).mpr ?_⟩
  exact_mod_cast k.isLt.le

theorem mix_fits {u v : Vector} {x y t : ℚ} (hu : Fits x u) (hv : Fits y v)
    (ht : 0 ≤ t ∧ t ≤ 1) : Fits ((1-t)*x + t*y) (mix u v t) := by
  constructor
  · rw [← hu.1, ← hv.1]
    unfold dot mix
    rw [mul_sum, mul_sum, ← sum_add_distrib]
    apply sum_congr rfl
    intro j _
    ring
  · intro j
    have hc : 0 ≤ 1-t := sub_nonneg.mpr ht.2
    calc
      |mix u v t j| ≤ |(1-t)*u j| + |t*v j| := abs_add_le ..
      _ = (1-t)*|u j| + t*|v j| := by simp only [abs_mul, abs_of_nonneg hc, abs_of_nonneg ht.1]
      _ ≤ (1-t)*limit j + t*limit j := add_le_add
        (mul_le_mul_of_nonneg_left (hu.2 j) hc) (mul_le_mul_of_nonneg_left (hv.2 j) ht.1)
      _ = limit j := by ring

theorem sum_linear (n : ℕ) (hn : 0 < n) (u v : Vector) (j : HighCol) :
    (∑ k : Fin n, linear (mix u v (fraction k)) j) =
      n*linear (mix u v (meanFraction n)) j := by
  calc
    _ = ∑ k : Fin n, (2*(bias j + u j) + (2*(v j-u j))*fraction k) := by
      apply sum_congr rfl
      intro k _
      unfold linear mix
      ring
    _ = _ := by
      rw [sum_add_distrib, sum_const, ← mul_sum, sum_fraction n hn]
      simp only [card_univ, Fintype.card_fin, nsmul_eq_mul, linear, mix]
      ring

/-- Per-coordinate quadratic at the piece mean plus the variance term. -/
def quadraticAverage (n : ℕ) (u v : Vector) : ℚ :=
  ∑ j, let m := mix u v (meanFraction n) j
       m^2 + 2*bias j*m + (v j - u j)^2*variance n

private theorem sum_quad_coordinate (n : ℕ) (hn : 0 < n) (u v : Vector) (j : HighCol) :
    (∑ k : Fin n, ((mix u v (fraction k) j)^2 + 2*bias j*mix u v (fraction k) j)) =
      n*((mix u v (meanFraction n) j)^2 + 2*bias j*mix u v (meanFraction n) j +
        (v j-u j)^2*variance n) := by
  calc
    _ = ∑ k : Fin n, (u j^2 + 2*bias j*u j +
        ((2*u j + 2*bias j)*(v j-u j))*fraction k + (v j-u j)^2*(fraction k)^2) := by
      apply sum_congr rfl
      intro k _
      unfold mix
      ring
    _ = _ := by
      rw [sum_add_distrib, sum_add_distrib, sum_const, ← mul_sum, ← mul_sum,
        sum_fraction, sum_fraction_sq]
      · simp only [card_univ, Fintype.card_fin, nsmul_eq_mul, mix]
        ring
      all_goals exact hn

theorem sum_quadratic (n : ℕ) (hn : 0 < n) (u v : Vector) :
    (∑ k : Fin n, quadratic (mix u v (fraction k))) = n*quadraticAverage n u v := by
  unfold quadratic quadraticAverage
  rw [sum_comm, mul_sum]
  exact sum_congr rfl fun j _ ↦ sum_quad_coordinate n hn u v j

end CalibrationInformation.Normal.Lower.Mean

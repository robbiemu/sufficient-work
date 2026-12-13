module

public import KVReads.Halfspace.Coefficient.Squares

/-!
# Coefficients for the integer halfspace reader

The runtime operand is the nonnegative dot deficit. The exponential is used
only in the specification. At a bin edge the tie belongs to the bin starting
there, and the last edge starts the omitted tail.
-/

@[expose] public section

namespace KVReads.Halfspace

open Coefficient

/-- Integer implementation of the manuscript's downward coefficient. -/
def slow (a p : ℕ) : ℕ :=
  if a = 0 then 2^p
  else if 12*p*dotUnit ≤ a then 0
  else truncate (refined a p) p

theorem slow_bounds (a p : ℕ) :
    (slow a p:ℝ) / 2^p ≤ weight a ∧ weight a - (slow a p:ℝ) / 2^p ≤ 2 / 2^p := by
  unfold slow
  split
  · subst a
    simp [weight, div_self]
    positivity
  split
  · rename_i h
    rw [Nat.cast_zero, zero_div, sub_zero]
    exact ⟨(weight_pos a).le, (weight_tail h).trans
      (div_le_div_of_nonneg_right (by norm_num) (by positivity))⟩
  rename_i h
  have hl := refined_bounds (lt_of_not_ge h)
  have hr := truncate_bounds (refined a p) p
  have hp := add_le_add hl.2 hr.2
  rw [sub_add_sub_cancel, ← add_div, one_add_one_eq_two] at hp
  exact ⟨hr.1.trans hl.1, hp⟩

theorem slow_le (a p : ℕ) : slow a p ≤ 2^p := by
  have h := (slow_bounds a p).1.trans (weight_le_one a)
  rw [div_le_one (by positivity)] at h
  exact_mod_cast h

def precision (n : ℕ) := n.size + 24
def step : ℕ := 2^263
def binCount (p : ℕ) := 96 * p
def edge (j : ℕ) := j * step
def binWeight (j p : ℕ) := slow (edge (j+1)) p

/-- This formula is a specification for a row. The reader uses counts and
signed sums, so it never looks up individual row deficits to compute it. -/
def coefficient (a p : ℕ) :=
  if a / step < binCount p then binWeight (a / step) p else 0

theorem precision_bound (n : ℕ) : 2*(n:ℝ) / 2^precision n ≤ 1 / 2^23 := by
  have hn : (n:ℝ) ≤ 2^n.size := by exact_mod_cast (Nat.lt_size_self n).le
  rw [precision, pow_add, div_le_div_iff₀ (by positivity) (by positivity)]
  linarith

theorem step_pos : 0 < step := by unfold step; positivity

set_option exponentiation.threshold 266 in
theorem unit_eq : dotUnit = 8 * step := by
  change 2^(3+263) = 2^3 * 2^263
  exact pow_add _ _ _

theorem step_bound : (step:ℝ) / scale ≤ 1/90 := by
  rw [div_le_div_iff₀ scale_pos (by norm_num), one_mul]
  refine le_trans ?_ scale_bounds.1
  rw [unit_eq, Nat.cast_mul, Nat.cast_ofNat]
  linarith

theorem bin_edges (a : ℕ) : edge (a/step) ≤ a ∧ a < edge (a/step+1) :=
  ⟨Nat.div_mul_le_self _ _, (Nat.div_lt_iff_lt_mul step_pos).mp (Nat.lt_succ_self _)⟩

theorem edge_weight {a e : ℕ} (ha : a ≤ e) (he : e ≤ a + step) :
    weight e ≤ weight a ∧ weight a - weight e ≤ weight a / 90 := by
  have hgap : ((e:ℝ)-a) / scale ≤ 1/90 :=
    (div_le_div_of_nonneg_right (sub_le_iff_le_add'.mpr (by exact_mod_cast he))
      scale_pos.le).trans step_bound
  have h := Real.add_one_le_exp (-(((e:ℝ)-a)/scale))
  have hp := mul_le_mul_of_nonneg_left h (weight_pos a).le
  have hh := mul_le_mul_of_nonneg_left hgap (weight_pos a).le
  have hr : weight a * Real.exp (-(((e:ℝ)-a)/scale)) = weight e := by
    unfold weight
    rw [← Real.exp_add]
    congr 1
    ring
  rw [hr] at hp
  refine ⟨Real.exp_le_exp.mpr (div_le_div_of_nonneg_right
    (neg_le_neg (by exact_mod_cast ha)) scale_pos.le), ?_⟩
  linarith only [hp, hh]

theorem tail_edge (p : ℕ) : edge (binCount p) = 12*p*dotUnit := by
  unfold edge binCount
  rw [unit_eq]
  ring

/-- Includes the aggregate effect of all unvisited rows, including ties and
the case in which an included coefficient rounds down to zero. -/
theorem coefficient_bounds (a p : ℕ) :
    0 ≤ weight a - (coefficient a p:ℝ) / 2^p ∧
    weight a - (coefficient a p:ℝ) / 2^p ≤ weight a / 90 + 2 / 2^p := by
  unfold coefficient binWeight
  split
  · have h := bin_edges a
    have he : edge (a/step+1) ≤ a+step := by
      rw [edge, Nat.succ_mul]
      exact Nat.add_le_add_right h.1 _
    have hb := edge_weight h.2.le he
    have hs := slow_bounds (edge (a/step+1)) p
    have hp := add_le_add hb.2 hs.2
    rw [sub_add_sub_cancel] at hp
    exact ⟨sub_nonneg.mpr (hs.1.trans hb.1), hp⟩
  · rename_i h
    have he : edge (binCount p) ≤ a := (Nat.le_div_iff_mul_le step_pos).mp (le_of_not_gt h)
    rw [tail_edge] at he
    rw [Nat.cast_zero, zero_div, sub_zero]
    have hp := weight_pos a
    exact ⟨hp.le, (weight_tail he).trans (le_add_of_nonneg_of_le (by positivity)
      (div_le_div_of_nonneg_right (by norm_num) (by positivity)))⟩

theorem coefficient_le (a p : ℕ) : coefficient a p ≤ 2^p := by
  unfold coefficient binWeight
  split
  · exact slow_le _ _
  · exact Nat.zero_le _

end KVReads.Halfspace

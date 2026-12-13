module

public import KVReads.Li.Grid.Summary

/-! # Paying at most one rounding allowance per block

A sum of maxima controls the total from below up to the block size.
For the reverse inequality each block exhibits its own original row.
This is why no distributional condition on the score spread is needed. -/

@[expose] public section

namespace KVReads.Li

open Finset
open Halfspace (precision precision_bound)

variable {B m H : ℕ}

/-- The numerator of the pre-mark bound has a known width. -/
theorem Summary.total_le (v : Summary B H) (p : ℕ)
    (hu : ∀ j h, v.upper j h ≤ 2^p + 2) (h : Fin H) :
    v.total h ≤ B * (2^p+2) := by
  simpa [Summary.total] using (sum_le_sum (s := univ) fun j _ => hu j h)

variable [NeZero B] [NeZero m]
variable {s : Scores B m H} {v : Summary B H}

theorem Sound.total_pos (hv : Sound s v) (h : Fin H) : 0 < v.total h :=
  sum_pos (fun j _ => hv.positive j h) univ_nonempty

noncomputable def Summary.bound (v : Summary B H) (m : ℕ) (h : Fin H) :=
  (v.total h:ℝ) / 2^precision (B*m)

omit [NeZero B] [NeZero m] in
theorem Summary.bound_eq (v : Summary B H) (m : ℕ) (h : Fin H) :
    v.bound m h = ∑ j, (v.upper j h:ℝ) / 2^precision (B*m) := by
  rw [bound, total, Nat.cast_sum, sum_div]

theorem Sound.one_le (hv : Sound s v) (h : Fin H) : 1 ≤ v.bound m h := by
  obtain ⟨⟨j,i⟩, he⟩ := max_witness s h
  have hw : weights s h (j,i) = 1 := by simp [weights, deficit, he]
  rw [Summary.bound_eq]
  exact (hw.ge.trans (hv.covers j h i)).trans
    (single_le_sum (f := fun k => (v.upper k h:ℝ) / 2^precision (B*m))
      (fun _ _ => by positivity) (mem_univ j))

theorem Sound.mass_lower (hv : Sound s v) (h : Fin H) :
    mass s h ≤ m * v.bound m h := by
  rw [mass, Fintype.sum_prod_type, Summary.bound_eq, mul_sum]
  refine sum_le_sum fun j _ => ?_
  simpa using (sum_le_sum (s := univ) fun i _ => hv.covers j h i)

private theorem error_budget (B m : ℕ) [NeZero m] :
    (B:ℝ) * (2 / 2^precision (B*m)) ≤ 1 := by
  have he := precision_bound (B*m)
  have hB : (B:ℝ) ≤ ↑(B*m) := by
    exact_mod_cast Nat.le_mul_of_pos_right B (NeZero.pos m)
  rw [← mul_div_assoc, mul_comm]
  exact (div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_left hB (by norm_num))
    (by positivity)).trans (he.trans (by norm_num))

theorem Sound.mass_upper (hv : Sound s v) (h : Fin H) :
    v.bound m h ≤ 2 * mass s h := by
  have hblock (j : Fin B) :
      (v.upper j h:ℝ) / 2^precision (B*m) ≤
        (∑ i, weights s h (j,i)) + 2 / 2^precision (B*m) := by
    obtain ⟨i, hi⟩ := hv.tight j h
    exact hi.trans (add_le_add_left
      (single_le_sum (fun k _ => (weight_pos s h (j,k)).le) (mem_univ i)) _)
  have he := (error_budget B m).trans (mass_ge_one s h)
  rw [Summary.bound_eq]
  refine (sum_le_sum fun j _ => hblock j).trans ?_
  rw [sum_add_distrib, sum_const, card_univ, Fintype.card_fin, nsmul_eq_mul,
    ← Fintype.sum_prod_type (weights s h), two_mul]
  exact add_le_add_right he _

end KVReads.Li

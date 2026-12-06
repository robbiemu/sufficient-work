module

public import KVReads.RefineKV.CenteredLogits
public import KVReads.RefineKV.Feedback.Bounds.Exponential
import Mathlib.Tactic

/-! Strict bounds for the margins and distortions of the three page types. -/

@[expose] public section

namespace KVReads.RefineKV.Switching

noncomputable def logitBound (x : ℝ) : ℝ := 8 * x / Real.sqrt 128

noncomputable def boxMargin (x : ℝ) : ℝ := 32 * (Real.cosh (logitBound x) - 1)

noncomputable def boxDistortion (x v : ℝ) : ℝ := 32 * v * Real.tanh (logitBound x / 2)

noncomputable def m : ℝ := boxMargin 12
noncomputable def n : ℝ := boxMargin 8
noncomputable def c : ℝ := boxMargin 1
noncomputable def a : ℝ := boxDistortion 12 1
noncomputable def b : ℝ := boxDistortion 8 (1 / 16)
noncomputable def f : ℝ := boxDistortion 1 1

open Feedback.Enclosure

/-- Halving the logit puts all three amplitudes in the range of the quartet's
exponential bounds. Squaring undoes the halving. -/
private theorem exp_interval (x l u : ℚ) (hx : 0 ≤ x) (hx' : x ≤ 16)
    (hl : l ≤ expLower (4 * x) ^ 2) (hu : expUpper (4 * x) ^ 2 ≤ u) :
    (l : ℝ) ≤ Real.exp (logitBound x) ∧ Real.exp (logitBound x) ≤ (u : ℝ) := by
  obtain ⟨h₁, h₂, h₃⟩ := exp_bounds (4 * x) (by positivity) (by linarith)
  have he : Real.exp (logitBound x) = Real.exp (((4 * x : ℚ) : ℝ) / Real.sqrt 128) ^ 2 := by
    rw [← Real.exp_nat_mul]
    congr 1
    unfold logitBound
    push_cast
    ring
  rw [he]
  constructor
  · exact (show (l : ℝ) ≤ (expLower (4 * x) : ℝ) ^ 2 by exact_mod_cast hl).trans
      (pow_le_pow_left₀ (zero_le_one.trans h₁) h₂ _)
  · exact (pow_le_pow_left₀ (Real.exp_pos _).le h₃ _).trans
      (show (expUpper (4 * x) : ℝ) ^ 2 ≤ (u : ℝ) by exact_mod_cast hu)

private theorem box_interval {x v l u : ℝ} (hv : 0 ≤ v) (hl : 0 < l)
    (he : l ≤ Real.exp (logitBound x) ∧ Real.exp (logitBound x) ≤ u) :
    16 * (l + 1 / u - 2) ≤ boxMargin x ∧ boxMargin x ≤ 16 * (u + 1 / l - 2) ∧
    32 * v * (1 - 2 / (l + 1)) ≤ boxDistortion x v ∧
    boxDistortion x v ≤ 32 * v * (1 - 2 / (u + 1)) := by
  obtain ⟨hlo, hhi⟩ := he
  have hm : boxMargin x =
      16 * (Real.exp (logitBound x) + 1 / Real.exp (logitBound x) - 2) := by
    rw [boxMargin, Real.cosh_eq, Real.exp_neg]
    ring
  have hd : boxDistortion x v = 32 * v * (1 - 2 / (Real.exp (logitBound x) + 1)) := by
    rw [boxDistortion, tanh_half]
    field_simp
    ring
  rw [hm, hd]
  refine ⟨?_, ?_, ?_, ?_⟩ <;> gcongr

theorem common_bounds : 77455 < m ∧ m < 77456 ∧ 31 < a ∧ a < 32 := by
  have he := exp_interval 12 (484295 / 100) (484297 / 100)
    (by norm_num) (by norm_num) (by decide +kernel) (by decide +kernel)
  simp only [Rat.cast_ofNat, Rat.cast_div] at he
  obtain ⟨hm, hm', hd, hd'⟩ := box_interval (v := 1) (by norm_num) (by norm_num) he
  exact ⟨lt_of_lt_of_le (by norm_num) hm, lt_of_le_of_lt hm' (by norm_num),
    lt_of_lt_of_le (by norm_num) hd, lt_of_le_of_lt hd' (by norm_num)⟩

theorem target_bounds : 4548 < n ∧ n < 4549 ∧ 1 < b ∧ b < 2 := by
  have he := exp_interval 8 (28624654 / 100000) (28625 / 100)
    (by norm_num) (by norm_num) (by decide +kernel) (by decide +kernel)
  simp only [Rat.cast_ofNat, Rat.cast_div] at he
  obtain ⟨hm, hm', hd, hd'⟩ := box_interval (v := 1 / 16) (by norm_num) (by norm_num) he
  exact ⟨lt_of_lt_of_le (by norm_num) hm, lt_of_le_of_lt hm' (by norm_num),
    lt_of_lt_of_le (by norm_num) hd, lt_of_le_of_lt hd' (by norm_num)⟩

theorem decoy_bounds : 8 < c ∧ c < 9 ∧ 10 < f ∧ f < 11 := by
  have he := exp_interval 1 (202 / 100) (203 / 100)
    (by norm_num) (by norm_num) (by decide +kernel) (by decide +kernel)
  simp only [Rat.cast_one, Rat.cast_ofNat, Rat.cast_div] at he
  obtain ⟨hm, hm', hd, hd'⟩ := box_interval (v := 1) (by norm_num) (by norm_num) he
  exact ⟨lt_of_lt_of_le (by norm_num) hm, lt_of_le_of_lt hm' (by norm_num),
    lt_of_lt_of_le (by norm_num) hd, lt_of_le_of_lt hd' (by norm_num)⟩

end KVReads.RefineKV.Switching

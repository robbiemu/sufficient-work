module

public import KVReads.Li.Grid.Cap

/-! # The deterministic cap budget

The maximum over tests is below their sum. For a paid level the
normalizing numerator cancels, independently for every test. -/

@[expose] public section

namespace KVReads.Li.Grid

open Finset
open Halfspace (precision)

variable {B m H : ℕ} [NeZero B] [NeZero m]
variable {s : Scores B m H} {v : Summary B H} {g : Grid H}

theorem covers (hv : Sound s v) (hg : Valid g) (j : Fin B) (i : Fin m) (h : Fin H) :
    min 1 (weights s h (j,i) / ((g h).threshold (precision (B*m)):ℝ)) ≤
      (cap v g (precision (B*m)) j:ℝ) := by
  have he := Rat.cast_le (K := ℝ) |>.mpr (cap_dominates v g (precision (B*m)) j h)
  rw [Rat.cast_min, Rat.cast_one] at he
  apply le_trans _ he
  apply min_le_min_left
  have hτ := Rat.cast_pos (K := ℝ) |>.mpr (Level.positive (hg h) (precision (B*m)))
  apply le_trans (div_le_div_of_nonneg_right (hv.covers j h i) hτ.le)
  apply le_of_eq
  obtain ⟨hs,hk⟩ := hg h
  rw [Level.threshold, ratio]
  push_cast
  field_simp

private theorem total_ratio (hv : Sound s v) (h : Fin H) :
    ∑ j, ratio (v.upper j h) (paidLevel v h) = (sampleBudget H:ℚ) := by
  have := hv.total_pos h
  simp only [paidLevel, ratio, ← sum_div, ← sum_mul, ← Nat.cast_sum]
  change (v.total h:ℚ) * sampleBudget H / v.total h = _
  field_simp

theorem budget [NeZero H] (hv : Sound s v) :
    (∑ j, (cap v (paidLevel v) (precision (B*m)) j:ℝ)) ≤ 1 + H * (sampleBudget H:ℝ) := by
  let p := precision (B*m)
  have h₁ : (∑ j, cap v (paidLevel v) p j) ≤ B * (1 / (2:ℚ)^p) + H * (sampleBudget H:ℚ) := by
    apply le_trans (sum_le_sum fun j _ => cap_sum_step v (paidLevel v) p j)
    rw [sum_add_distrib, sum_comm (s := univ) (t := univ)]
    simp only [total_ratio hv, sum_const, card_univ, Fintype.card_fin, nsmul_eq_mul, le_refl]
  have h₂ : (B:ℚ) * (1/2^p) ≤ 1 := by
    have hb : B ≤ 2^p :=
      (Nat.le_mul_of_pos_right B (NeZero.pos m)).trans
        ((Nat.lt_size_self _).le.trans (Nat.pow_le_pow_right (by decide)
          (by unfold p precision; omega)))
    rw [← mul_div_assoc, mul_one, div_le_one (by positivity)]
    exact_mod_cast hb
  have h₃ : (∑ j, cap v (paidLevel v) p j) ≤ 1 + H * (sampleBudget H:ℚ) :=
    h₁.trans (add_le_add_left h₂ _)
  exact_mod_cast h₃

end KVReads.Li.Grid

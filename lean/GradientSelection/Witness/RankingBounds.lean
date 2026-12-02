module

public import Mathlib.Analysis.Complex.ExponentialBounds
public import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity

/-! Exact ordering and alignment bounds from the ReLU panel's symbolic gradient table. -/

@[expose] public section

namespace GradientSelection.Witness

theorem logTwoSquared_bounds :
    4 / 9 < Real.log 2 ^ 2 ∧ Real.log 2 ^ 2 < 9 / 16 := by
  have hlo : (2 : ℝ) / 3 < Real.log 2 := by linarith [Real.log_two_gt_d9]
  have hhi : Real.log 2 < (3 : ℝ) / 4 := by linarith [Real.log_two_lt_d9]
  constructor
  · convert pow_lt_pow_left₀ hlo (by norm_num : 0 ≤ (2 : ℝ) / 3) (by decide : 2 ≠ 0) using 1
    norm_num
  · convert pow_lt_pow_left₀ hhi (by linarith : 0 ≤ Real.log 2) (by decide : 2 ≠ 0) using 1
    norm_num

noncomputable def headH : ℝ := 188 / 135
noncomputable def headD : ℝ := 143 / 255
noncomputable def normH (t : ℝ) : ℝ := 34 / 81 + (3457 / 432) * t
noncomputable def normD (t : ℝ) : ℝ := 20 / 289 + (8659 / 4624) * t

noncomputable def scoreH (positive : Bool) (t : ℝ) : ℝ :=
  headH + (if positive then 8359 / 270 else 6323 / 540) * t

noncomputable def scoreD (positive : Bool) (t : ℝ) : ℝ :=
  headD + (if positive then 1553 / 1020 else 3932 / 255) * t

private theorem squaredScore_mono {a b s t : ℝ}
    (ha : 0 ≤ a) (hab : a ≤ b) (ht : 0 < t) (hts : t ≤ s) :
    a ^ 2 / s ≤ b ^ 2 / t := by
  exact (div_le_div_of_nonneg_left (sq_nonneg a) ht hts).trans
    (div_le_div_of_nonneg_right (pow_le_pow_left₀ ha hab 2) ht.le)

theorem headRanking : headD < headH ∧ headD ^ 2 / normD 0 < headH ^ 2 / normH 0 := by
  norm_num [headD, headH, normD, normH]

/-- The gradient table implies opposite dot and cosine orderings throughout the interval
used to enclose the square of the logarithm of two. -/
theorem reversedRanking_of_gradientTable (t : ℝ) (hlo : 4 / 9 < t) (hhi : t < 9 / 16) :
    scoreD true t < scoreH true t ∧ scoreH false t < scoreD false t ∧
      scoreD true t ^ 2 / normD t < scoreH true t ^ 2 / normH t ∧
      scoreH false t ^ 2 / normH t < scoreD false t ^ 2 / normD t := by
  have ht : 0 < t := by linarith
  have hnH : 0 < normH t := by dsimp [normH]; positivity
  have hnD : 0 < normD t := by dsimp [normD]; positivity
  have hHlow (p : Bool) : scoreH p (4 / 9) ≤ scoreH p t := by
    cases p <;> simp [scoreH, headH] <;> linarith
  have hDlow (p : Bool) : scoreD p (4 / 9) ≤ scoreD p t := by
    cases p <;> simp [scoreD, headD] <;> linarith
  have hHhi (p : Bool) : scoreH p t ≤ scoreH p (9 / 16) := by
    cases p <;> simp [scoreH, headH] <;> linarith
  have hDhi (p : Bool) : scoreD p t ≤ scoreD p (9 / 16) := by
    cases p <;> simp [scoreD, headD] <;> linarith
  have hnHhi : normH t ≤ normH (9 / 16) := by dsimp [normH]; linarith
  have hnDhi : normD t ≤ normD (9 / 16) := by dsimp [normD]; linarith
  have hnHlo : normH (4 / 9) ≤ normH t := by dsimp [normH]; linarith
  have hnDlo : normD (4 / 9) ≤ normD t := by dsimp [normD]; linarith
  refine ⟨?_, ?_, ?_, ?_⟩
  · simp [scoreD, scoreH, headD, headH]
    linarith
  · simp [scoreD, scoreH, headD, headH]
    linarith
  · calc
      _ ≤ scoreD true (9 / 16) ^ 2 / normD (4 / 9) :=
        squaredScore_mono ((by norm_num [scoreD, headD] : 0 ≤ scoreD true (4 / 9)).trans (hDlow true))
          (hDhi true) (by norm_num [normD]) hnDlo
      _ < scoreH true (4 / 9) ^ 2 / normH (9 / 16) := by
        norm_num [scoreD, scoreH, normD, normH, headD, headH]
      _ ≤ _ := squaredScore_mono (by norm_num [scoreH, headH]) (hHlow true) hnH hnHhi
  · calc
      _ ≤ scoreH false (9 / 16) ^ 2 / normH (4 / 9) :=
        squaredScore_mono ((by norm_num [scoreH, headH] : 0 ≤ scoreH false (4 / 9)).trans (hHlow false))
          (hHhi false) (by norm_num [normH]) hnHlo
      _ < scoreD false (4 / 9) ^ 2 / normD (9 / 16) := by
        norm_num [scoreD, scoreH, normD, normH, headD, headH]
      _ ≤ _ := squaredScore_mono (by norm_num [scoreD, headD]) (hDlow false) hnD hnDhi

/-- The population alignment magnitude bound using the paper's variance estimates. -/
theorem populationMagnitude_gt {s a b : ℝ} (hs : 1745 / 46818 ≤ s)
    (ha : 0 ≤ a) (hb : 0 ≤ b) (ha' : a ≤ 1 / 4608) (hb' : b ≤ 1 / 4608) :
    99 / 100 < s / √((s + a) * (s + b)) := by
  have hs0 : 0 < s := by linarith
  have hl : 0 < s + 1 / 4608 := by positivity
  have hh : √((s + a) * (s + b)) ≤ s + 1 / 4608 := by
    have hprod := mul_le_mul (show s + a ≤ s + 1 / 4608 by linarith)
      (show s + b ≤ s + 1 / 4608 by linarith) (by positivity : 0 ≤ s + b) hl.le
    have h := Real.sqrt_le_sqrt hprod
    simpa only [← pow_two, Real.sqrt_sq hl.le] using h
  have hden : 0 < √((s + a) * (s + b)) := by positivity
  apply (lt_div_iff₀ hden).mpr
  have hmul := mul_le_mul_of_nonneg_left hh (by norm_num : 0 ≤ (99 : ℝ) / 100)
  linarith

end GradientSelection.Witness

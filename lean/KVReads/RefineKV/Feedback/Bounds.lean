module

public import KVReads.RefineKV.CenteredLogits
public import KVReads.RefineKV.Feedback.Bounds.Exponential
import Mathlib.Tactic

/-! The six columns of Appendix A and the four feedback inequalities. -/

@[expose] public section

namespace KVReads.RefineKV.Feedback

/-- The logit of a positive key at the coordinate selected by head `h`. -/
noncomputable def logitBound (h : Fin 6) (amplitude : ℝ) : ℝ :=
  ((249 + (h.val : ℝ)) / 32) * amplitude / Real.sqrt 128

noncomputable def boxMargin (h : Fin 6) (amplitude : ℝ) : ℝ :=
  32 * (Real.cosh (logitBound h amplitude) - 1)

noncomputable def boxDistortion (h : Fin 6) (amplitude : ℝ) : ℝ :=
  32 * Real.tanh (logitBound h amplitude / 2)

theorem logitBound_pos (h : Fin 6) {amplitude : ℝ} (ha : 0 < amplitude) :
    0 < logitBound h amplitude := by
  unfold logitBound
  positivity

/-- Strict lower endpoints of the A margins in the manuscript. -/
def mFloor : Fin 6 → ℕ := ![3891, 3979, 4068, 4160, 4254, 4350]

/-- Strict lower endpoints of the active B margins in the manuscript. -/
def nFloor : Fin 6 → ℕ := ![322, 326, 330, 335, 340, 344]

open Enclosure

private def numerator (h : Fin 6) (c : ℚ) : ℚ := (249 + (h.val : ℚ)) / 32 * c

/- In these factorizations each factor is increasing and nonnegative for y ≥ 1. -/
private def margin {K : Type*} [Field K] (y : K) : K := 16 * (y - 1) * (1 - 1 / y)

private def distortion {K : Type*} [Field K] (y : K) : K := 32 * (1 - 2 / (y + 1))

private theorem margin_mono {y z : ℝ} (hy : 1 ≤ y) (hyz : y ≤ z) :
    margin y ≤ margin z := by
  have hz := hy.trans hyz
  have : 0 ≤ 1 - 1 / y := sub_nonneg.mpr ((div_le_one (by positivity)).mpr hy)
  unfold margin
  gcongr

private theorem distortion_mono {y z : ℝ} (hy : 1 ≤ y) (hyz : y ≤ z) :
    distortion y ≤ distortion z := by
  unfold distortion
  gcongr

private theorem boxMargin_eq (h : Fin 6) (c : ℝ) :
    boxMargin h c = margin (Real.exp (logitBound h c)) := by
  rw [boxMargin, Real.cosh_eq, Real.exp_neg, margin]
  field_simp
  ring

private theorem boxDistortion_eq (h : Fin 6) (c : ℝ) :
    boxDistortion h c = distortion (Real.exp (logitBound h c)) := by
  rw [boxDistortion, tanh_half, distortion]
  field_simp
  ring

theorem distortion_lt (h : Fin 6) : boxDistortion h (9 / 2) < boxDistortion h 8 := by
  simp only [boxDistortion_eq, distortion, logitBound]
  gcongr
  norm_num

private theorem box_bounds (h : Fin 6) (c : ℚ) (hc : 0 ≤ c) (hc' : c ≤ 8) :
    let l := expLower (numerator h c)
    let u := expUpper (numerator h c)
    ((margin l : ℚ) : ℝ) ≤ boxMargin h c ∧ boxMargin h c ≤ ((margin u : ℚ) : ℝ) ∧
      ((distortion l : ℚ) : ℝ) ≤ boxDistortion h c ∧
        boxDistortion h c ≤ ((distortion u : ℚ) : ℝ) := by
  have hh : (h.val : ℚ) < 6 := by exact_mod_cast h.isLt
  have ha0 : 0 ≤ numerator h c := by unfold numerator; positivity
  have ha64 : numerator h c ≤ 64 := by
    calc
      numerator h c ≤ 8 * 8 := mul_le_mul (by linarith) hc' hc (by norm_num)
      _ = 64 := by norm_num
  obtain ⟨h₁, hl, hu⟩ := exp_bounds (numerator h c) ha0 ha64
  have he : (numerator h c : ℝ) / Real.sqrt 128 = logitBound h c := by
    unfold numerator logitBound
    push_cast
    rfl
  rw [he] at hl hu
  simp only [boxMargin_eq, boxDistortion_eq, margin, distortion]
  push_cast
  exact ⟨margin_mono h₁ hl, margin_mono (h₁.trans hl) hu,
    distortion_mono h₁ hl, distortion_mono (h₁.trans hl) hu⟩

private theorem rational_endpoints :
    ∀ h : Fin 6,
      (mFloor h : ℚ) < margin (expLower (numerator h 8)) ∧
      margin (expUpper (numerator h 8)) < (mFloor h : ℚ) + 1 ∧
      (nFloor h : ℚ) < margin (expLower (numerator h (9 / 2))) ∧
      margin (expUpper (numerator h (9 / 2))) < (nFloor h : ℚ) + 1 ∧
      29 < distortion (expLower (numerator h (9 / 2))) ∧
      distortion (expUpper (numerator h (9 / 2))) < 294 / 10 := by
  decide +kernel

/-- All entries in Appendix A are strict. No transcendental evaluations enter the table. -/
theorem enclosures (h : Fin 6) :
    (mFloor h : ℝ) < boxMargin h 8 ∧ boxMargin h 8 < (mFloor h : ℝ) + 1 ∧
    (nFloor h : ℝ) < boxMargin h (9 / 2) ∧ boxMargin h (9 / 2) < (nFloor h : ℝ) + 1 ∧
    29 < boxDistortion h (9 / 2) ∧ boxDistortion h (9 / 2) < 294 / 10 := by
  obtain ⟨ml, mu, nl, nu, bl, bu⟩ := rational_endpoints h
  obtain ⟨ml', mu', _⟩ := box_bounds h 8 (by norm_num) le_rfl
  obtain ⟨nl', nu', bl', bu'⟩ := box_bounds h (9 / 2) (by norm_num) (by norm_num)
  have hb := (Rat.cast_lt (K := ℝ)).mpr bu
  simp only [Rat.cast_div, Rat.cast_ofNat] at ml' mu' nl' nu' bl' bu' hb
  exact ⟨lt_of_lt_of_le (by exact_mod_cast ml) ml', lt_of_le_of_lt mu' (by exact_mod_cast mu),
    lt_of_lt_of_le (by exact_mod_cast nl) nl', lt_of_le_of_lt nu' (by exact_mod_cast nu),
    lt_of_lt_of_le (by exact_mod_cast bl) bl', bu'.trans_lt hb⟩

theorem boxMargin_pos (h : Fin 6) : 0 < boxMargin h (9 / 2) :=
  lt_of_le_of_lt (Nat.cast_nonneg _) (enclosures h).2.2.1

private theorem ratio_endpoints (h : Fin 6) :
    let m : ℝ := mFloor h
    let n : ℝ := nFloor h
    10 * (n + 1) < m ∧ 243 * (n + 1) < 16385 + 16 * m ∧
    16385 + 16 * (m + 1) < 251 * n ∧ 3000 * (n + 1) < 16385 + 256 * m ∧
    294 / 10 < 92 / 1000 * n := by
  fin_cases h <;> norm_num [mFloor, nFloor]

/-- The four strict ratios for the light and heavy masses after opening A. -/
theorem ratios (h : Fin 6) :
    let m := boxMargin h 8
    let n := boxMargin h (9 / 2)
    let b := boxDistortion h (9 / 2)
    10 < m / n ∧ 243 < (16385 + 16 * m) / n ∧ (16385 + 16 * m) / n < 251 ∧
      3000 < (16385 + 256 * m) / n ∧ 0 < b / n ∧ b / n < 92 / 1000 := by
  obtain ⟨ml, mu, nl, nu, bl, bu⟩ := enclosures h
  obtain ⟨hm, hl, hl', hu, hb⟩ := ratio_endpoints h
  have hn := boxMargin_pos h
  simp only [lt_div_iff₀ hn, div_lt_iff₀ hn]
  exact ⟨by linarith only [hm, ml, nu], by linarith only [hl, ml, nu],
    by linarith only [hl', mu, nl], by linarith only [hu, ml, nu],
    by linarith only [bl], by linarith only [hb, bu, nl]⟩

end KVReads.RefineKV.Feedback

module

public import FixedGridQuantization.Ternary
public import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum

/-! Possible individual contributions under a positive diagonal gauge. -/

@[expose] public section

namespace FixedGridQuantization.Scalar

noncomputable def diagonalChannel (a b t : ℝ) : ℝ := ternary (t * a) * ternary (b / t)

private theorem ternaryProduct_cases (x y : ℝ) :
    ternary x * ternary y = 0 ∨
    ternary x * ternary y = 1 ∧ 1 / 4 < x * y ∨
    ternary x * ternary y = -1 ∧ x * y < -(1 / 4) := by
  rcases ternary_mem x with hx | hx | hx <;> rcases ternary_mem y with hy | hy | hy <;>
    rw [hx, hy] <;> norm_num
  · have h := (ternary_eq_neg_one_iff x).mp hx
    have h' := (ternary_eq_neg_one_iff y).mp hy
    nlinarith [mul_pos (sub_pos.mpr h) (sub_pos.mpr h')]
  · have h := (ternary_eq_neg_one_iff x).mp hx
    have h' := (ternary_eq_one_iff y).mp hy
    nlinarith [mul_pos (sub_pos.mpr h) (sub_pos.mpr h')]
  · have h := (ternary_eq_one_iff x).mp hx
    have h' := (ternary_eq_neg_one_iff y).mp hy
    nlinarith [mul_pos (sub_pos.mpr h) (sub_pos.mpr h')]
  · have h := (ternary_eq_one_iff x).mp hx
    have h' := (ternary_eq_one_iff y).mp hy
    nlinarith [mul_pos (sub_pos.mpr h) (sub_pos.mpr h')]

theorem diagonalChannel_cases (a b : ℝ) {t : ℝ} (ht : 0 < t) :
    diagonalChannel a b t = 0 ∨
    diagonalChannel a b t = 1 ∧ 1 / 4 < a * b ∨
    diagonalChannel a b t = -1 ∧ a * b < -(1 / 4) := by
  simpa only [diagonalChannel, show t * a * (b / t) = a * b by field_simp] using
    ternaryProduct_cases (t * a) (b / t)

theorem diagonalChannel_zero (a b : ℝ) : ∃ t : ℝ, 0 < t ∧ diagonalChannel a b t = 0 := by
  by_cases ha : a = 0
  · refine ⟨1, zero_lt_one, ?_⟩
    norm_num [diagonalChannel, ha, ternary]
  · let t := (1 / 2) / |a|
    have hpos := abs_pos.mpr ha
    have ht : 0 < t := div_pos (by norm_num) hpos
    have hbnd : |t * a| ≤ 1 / 2 := by
      rw [abs_mul, abs_of_pos ht]
      exact (div_mul_cancel₀ _ hpos.ne').le
    refine ⟨t, ht, ?_⟩
    rw [diagonalChannel, (ternary_eq_zero_iff _).mpr (abs_le.mp hbnd), zero_mul]

private theorem diagonalChannel_nonzero (a b : ℝ) (hab : 1 / 4 < |a * b|) :
    ∃ t : ℝ, 0 < t ∧ diagonalChannel a b t ≠ 0 := by
  have ha : a ≠ 0 := by rintro rfl; norm_num at hab
  let s := Real.sqrt |a * b|
  have hs : 1 / 2 < s := by
    apply (Real.lt_sqrt (by norm_num : (0 : ℝ) ≤ 1 / 2)).mpr
    norm_num at *
    linarith
  have hspos : 0 < s := lt_trans (by norm_num) hs
  have hapos := abs_pos.mpr ha
  let t := s / |a|
  have ht : 0 < t := div_pos hspos hapos
  have hx : |t * a| = s := by
    rw [abs_mul, abs_of_pos ht]
    exact div_mul_cancel₀ _ hapos.ne'
  have hy : |b / t| = s := by
    rw [abs_div, abs_of_pos ht, div_eq_iff ht.ne']
    change |b| = s * (s / |a|)
    rw [← mul_div_assoc, eq_div_iff hapos.ne', ← sq, Real.sq_sqrt (abs_nonneg _),
      abs_mul, mul_comm]
  have hnonzero {x : ℝ} (h : |x| = s) : ternary x ≠ 0 := by
    intro hz
    exact hs.not_ge (h ▸ abs_le.mpr ((ternary_eq_zero_iff x).mp hz))
  exact ⟨t, ht, mul_ne_zero (hnonzero hx) (hnonzero hy)⟩

theorem diagonalChannel_one (a b : ℝ) (hab : 1 / 4 < a * b) :
    ∃ t : ℝ, 0 < t ∧ diagonalChannel a b t = 1 := by
  obtain ⟨t, ht, hn⟩ := diagonalChannel_nonzero a b (hab.trans_le (le_abs_self _))
  refine ⟨t, ht, ?_⟩
  rcases diagonalChannel_cases a b ht with hz | h | h
  · exact (hn hz).elim
  · exact h.1
  · linarith [h.2]

theorem diagonalChannel_neg_one (a b : ℝ) (hab : a * b < -(1 / 4)) :
    ∃ t : ℝ, 0 < t ∧ diagonalChannel a b t = -1 := by
  have habs : 1 / 4 < |a * b| := by
    rw [abs_of_neg (lt_trans hab (by norm_num))]
    linarith
  obtain ⟨t, ht, hn⟩ := diagonalChannel_nonzero a b habs
  refine ⟨t, ht, ?_⟩
  rcases diagonalChannel_cases a b ht with hz | h | h
  · exact (hn hz).elim
  · linarith [h.2]
  · exact h.1

end FixedGridQuantization.Scalar

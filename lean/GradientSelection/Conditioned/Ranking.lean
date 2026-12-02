module

public import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith

/-! Score comparisons on the positive, negative, and zero numerator strata.
The Boolean argument says whether the proposed winner has priority in a tie. -/

@[expose] public section

namespace GradientSelection.Conditioned

/-- The lower endpoint may tie the upper endpoint exactly when priority allows it. -/
def cutoff (allowTie : Bool) (lower upper : ℝ) : Prop :=
  if allowTie then lower ≤ upper else lower < upper

/-- The affine pair test, with squared full norms as its last two arguments. -/
def signedCut (allowTie : Bool) (qi qj vi vj : ℝ) : Prop :=
  if 0 < qi ∧ 0 < qj then cutoff allowTie (vi / qi ^ 2) (vj / qj ^ 2)
  else if qi < 0 ∧ qj < 0 then cutoff allowTie (vj / qj ^ 2) (vi / qi ^ 2)
  else if qi = 0 ∧ qj = 0 then allowTie = true
  else qj < qi

private theorem positive_pair (tie : Bool) {qi qj ni nj : ℝ}
    (hi : 0 < qi) (hj : 0 < qj) (hni : 0 < ni) (hnj : 0 < nj) :
    cutoff tie (qj / nj) (qi / ni) ↔ cutoff tie (ni ^ 2 / qi ^ 2) (nj ^ 2 / qj ^ 2) := by
  have hri := div_pos hni hi
  have hrj := div_pos hnj hj
  rw [← inv_div (a := ni) (b := qi), ← inv_div (a := nj) (b := qj), ← div_pow, ← div_pow]
  cases tie
  · exact (inv_lt_inv₀ hrj hri).trans (sq_lt_sq₀ hri.le hrj.le).symm
  · exact (inv_le_inv₀ hrj hri).trans (sq_le_sq₀ hri.le hrj.le).symm

private theorem negative_pair (tie : Bool) {qi qj ni nj : ℝ}
    (hi : qi < 0) (hj : qj < 0) (hni : 0 < ni) (hnj : 0 < nj) :
    cutoff tie (qj / nj) (qi / ni) ↔ cutoff tie (nj ^ 2 / qj ^ 2) (ni ^ 2 / qi ^ 2) := by
  have h := positive_pair tie (neg_pos.mpr hj) (neg_pos.mpr hi) hnj hni
  cases tie <;> simpa [cutoff, neg_div] using h

/-- The signed affine comparison has exactly the same strict and weak boundaries as the
actual scores. A zero numerator permits a zero-length row. -/
theorem score_iff_signedCut (tie : Bool) (qi qj ni nj : ℝ)
    (hi : qi ≠ 0 → 0 < ni) (hj : qj ≠ 0 → 0 < nj) :
    cutoff tie (qj / nj) (qi / ni) ↔ signedCut tie qi qj (ni ^ 2) (nj ^ 2) := by
  rcases lt_trichotomy qi 0 with hqi | rfl | hqi <;>
    rcases lt_trichotomy qj 0 with hqj | rfl | hqj
  · simpa [signedCut, hqi, hqj, hqi.not_gt] using negative_pair tie hqi hqj (hi hqi.ne) (hj hqj.ne)
  · have h := div_neg_of_neg_of_pos hqi (hi hqi.ne)
    cases tie <;> simp [signedCut, cutoff, hqi.not_gt, hqi.ne, h.not_gt, h.not_ge]
  · have hn := div_neg_of_neg_of_pos hqi (hi hqi.ne)
    have hp := div_pos hqj (hj hqj.ne')
    have h := hn.trans hp
    cases tie <;> simp [signedCut, cutoff, hqi.not_gt, hqj.not_gt, hqi.ne,
      (hqi.trans hqj).not_gt, h.not_ge, h.not_gt]
  · have h := div_neg_of_neg_of_pos hqj (hj hqj.ne)
    cases tie <;> simp [signedCut, cutoff, hqj, hqj.ne, h, h.le]
  · cases tie <;> simp [signedCut, cutoff]
  · have h := div_pos hqj (hj hqj.ne')
    cases tie <;> simp [signedCut, cutoff, hqj.ne', hqj.not_gt, h.not_ge, h.not_gt]
  · have hp := div_pos hqi (hi hqi.ne')
    have hn := div_neg_of_neg_of_pos hqj (hj hqj.ne)
    have h := hn.trans hp
    cases tie <;> simp [signedCut, cutoff, hqj.not_gt, hqi.not_gt, hqi.ne', hqj.trans hqi, h, h.le]
  · have h := div_pos hqi (hi hqi.ne')
    cases tie <;> simp [signedCut, cutoff, hqi, hqi.ne', h, h.le]
  · simpa [signedCut, hqi, hqj] using positive_pair tie hqi hqj (hi hqi.ne') (hj hqj.ne')

end GradientSelection.Conditioned

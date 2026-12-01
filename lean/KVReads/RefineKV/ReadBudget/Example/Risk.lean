module

public import KVReads.RefineKV.ReadBudget.Example.Pages
import Mathlib.Tactic

/-! An individual closed page's RefineKV risk can increase after another page opens. -/

@[expose] public section

namespace KVReads.RefineKV.Example

open scoped BigOperators

noncomputable def threeScores (i : Fin 3) : ℝ :=
  if i = 0 then -Real.log 2 else if i = 1 then 0 else Real.log 2

private theorem threeScores_mean : realMean threeScores = 0 := by
  norm_num [realMean, Fin.sum_univ_three, threeScores]

/-- The three rows have scores minus log 2, zero, and plus log 2, and all their values are zero. -/
noncomputable def threeRowPage : Page ℝ where
  rows := 3
  rows_pos := by decide
  score := threeScores
  value := fun _ ↦ 0
  delta := Real.log 2
  cap := 0
  deviation_le := fun i ↦ by
    rw [threeScores_mean, sub_zero]
    have hlog : 0 ≤ Real.log 2 := Real.log_nonneg (by norm_num)
    unfold threeScores
    split
    · simpa only [abs_neg, abs_of_nonneg hlog] using (le_rfl : Real.log 2 ≤ Real.log 2)
    · split
      · simpa only [abs_zero] using hlog
      · exact (abs_of_nonneg hlog).le
  norm_value_le := fun _ ↦ by simp

private theorem threeRow_coefficients :
    threeRowPage.centroidMass = 3 ∧ threeRowPage.exactMass = 7 / 2 ∧
      threeRowPage.massMargin = 3 / 4 ∧ threeRowPage.distortion 1 = 0 := by
  have ha : threeRowPage.centroidMass = 3 := by
    change (3 : ℝ) * Real.exp (realMean threeScores) = 3
    rw [threeScores_mean, Real.exp_zero, mul_one]
  refine ⟨ha, ?_, ?_, ?_⟩
  · change (∑ i, Real.exp (threeScores i)) = 7 / 2
    norm_num [Fin.sum_univ_three, threeScores, Real.exp_neg,
      Real.exp_log (by norm_num : (0 : ℝ) < 2)]
  · rw [Page.massMargin, ha]
    change 3 * (Real.cosh (Real.log 2) - 1) = 3 / 4
    rw [cosh_log_two]
    norm_num
  · norm_num [Page.distortion, threeRowPage]

/-- Open the three-row page (false), leaving the two opposite-logit rows (true) closed.
The suffix is a single unit-valued, zero-logit row, so its mass and the global norm cap are one. -/
noncomputable def riskPages : Bool → Page ℝ
  | false => threeRowPage
  | true => symmetric 1 (by decide) 0

noncomputable def riskTable : PageTable Bool := tableOfPages riskPages 1 1

private theorem risk_coefficients (c : Bool) :
    riskTable.approxMass c = (if c then 2 else 3) ∧ riskTable.exactMass c = (if c then 5 / 2 else 7 / 2) ∧
      riskTable.margin c = (if c then 1 / 2 else 3 / 4) ∧ riskTable.distortion c = 0 := by
  cases c with
  | false => exact threeRow_coefficients
  | true =>
    obtain ⟨ha, hz, hm, hd⟩ := symmetric_coefficients 1 (by decide) 0
    norm_num [riskTable, tableOfPages, riskPages, ha, hz, hm, hd]

/-- As the cosh-weighted total falls from 29/4 to 7, the surviving page's raw risk
rises from 2/29 to 1/14. -/
theorem surviving_page_risk_increases :
    let before := riskTable.totals ∅
    let after := riskTable.totals {false}
    let risk := fun s : Totals ℝ ↦ s.pageRisk (riskTable.margin true) (riskTable.distortion true)
    before.mass + before.margin = 29 / 4 ∧ after.mass + after.margin = 7 ∧
      risk before = 2 / 29 ∧ risk after = 1 / 14 ∧ risk before < risk after := by
  have hb : riskTable.totals ∅ = (⟨6, 5 / 4, 0⟩ : Totals ℝ) := by
    unfold PageTable.totals PageTable.initialMass
    simp only [Finset.sum_empty, Finset.sdiff_empty, Fintype.sum_bool, add_zero,
      (risk_coefficients true).1, (risk_coefficients false).1, (risk_coefficients true).2.2.1,
      (risk_coefficients false).2.2.1, (risk_coefficients true).2.2.2, (risk_coefficients false).2.2.2]
    change (⟨1 + _, _, _⟩ : Totals ℝ) = _
    norm_num
  have ha : riskTable.totals {false} = (⟨13 / 2, 1 / 2, 0⟩ : Totals ℝ) := by
    rw [show ({false} : Finset Bool) = insert false ∅ from rfl,
      PageTable.totals_insert _ _ (by simp), hb, (risk_coefficients false).1,
      (risk_coefficients false).2.1, (risk_coefficients false).2.2.1, (risk_coefficients false).2.2.2]
    norm_num [Totals.update, Totals.updateWith]
  dsimp only
  rw [hb, ha, (risk_coefficients true).2.2.1, (risk_coefficients true).2.2.2]
  norm_num [Totals.pageRisk]

end KVReads.RefineKV.Example

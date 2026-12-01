module

public import KVReads.RefineKV.ReadBudget.Example.Risk
public import KVReads.RefineKV.ReadBudget.Floor
import Mathlib.Tactic

/-! The companion's two-page read-price example, evaluated from its original rows. -/

@[expose] public section

namespace KVReads.RefineKV.Example

open scoped BigOperators

/-- False labels the two zero-logit rows and true labels the eight rows at ±log 2. -/
noncomputable def pages : Bool → Page ℝ
  | false => flat 2 (by decide) 1
  | true => symmetric 4 (by decide) 1

/-- The suffix is one additional zero-logit row of value one. -/
noncomputable def suffix : Page ℝ := flat 1 (by decide) 1

noncomputable def table : PageTable Bool := tableOfPages pages suffix.exactMass 1

noncomputable def rowPrice (c : Bool) : ℝ := (pages c).rows

theorem suffix_mass_value : suffix.exactMass = 1 ∧ suffix.exactValue = 1 := by
  constructor
  · simpa only [suffix, Nat.cast_one] using (flat_coefficients 1 (by decide) 1).2.1
  · change (∑ i, suffix.rowWeight i * 1) = 1
    simpa only [mul_one] using suffix.rowWeight_sum

/-- The production table computes the centroid/exact masses and the two error coefficients. -/
theorem coefficients (c : Bool) :
    table.approxMass c = (if c then 8 else 2) ∧ table.exactMass c = (if c then 10 else 2) ∧
      table.margin c = (if c then 2 else 0) ∧ table.distortion c = (if c then 8 / 3 else 0) := by
  cases c with
  | false =>
    obtain ⟨ha, hz, hm, hd⟩ := flat_coefficients 2 (by decide) 1
    norm_num [table, tableOfPages, pages, ha, hz, hm, hd]
  | true =>
    obtain ⟨ha, hz, hm, hd⟩ := symmetric_coefficients 4 (by decide) 1
    norm_num [table, tableOfPages, pages, ha, hz, hm, hd]

theorem initial_mass : table.initialMass = 11 := by
  rw [PageTable.initialMass, Fintype.sum_bool, (coefficients true).1, (coefficients false).1]
  change suffix.exactMass + _ = _
  rw [suffix_mass_value.1]
  norm_num

private theorem gain (c : Bool) : table.gain c = (if c then 2 else 0) := by
  rw [PageTable.gain, (coefficients c).1, (coefficients c).2.1]
  cases c <;> norm_num

/-- If all profit is on the long page, taking a fraction b/price of it attains the
matching upper bound at the dual cutoff w/price. -/
private theorem fractional_long (w price : Bool → ℝ) {b : ℝ} (hb : 0 ≤ b)
    (hPrice : ∀ c, 0 < price c) (hShort : w false = 0) (hLong : 0 ≤ w true)
    (hFits : b ≤ price true) :
    fractionalValue Finset.univ w price b = w true * (b / price true) := by
  have hw : ∀ c ∈ (Finset.univ : Finset Bool), 0 ≤ w c := by
    intro c _
    cases c
    · rw [hShort]
    · exact hLong
  have greatest := fractionalValue_isGreatest Finset.univ w price hb (fun c _ ↦ hPrice c) hw
  let x : Bool → ℝ := fun c ↦ if c then b / price true else 0
  have hx : FractionalFeasible Finset.univ price b x := by
    constructor
    · intro c _
      cases c
      · norm_num [x]
      · exact ⟨div_nonneg hb (hPrice true).le, (div_le_one (hPrice true)).2 hFits⟩
    · rw [Fintype.sum_bool]
      simp only [x, ↓reduceIte, Bool.false_eq_true, mul_zero, add_zero]
      rw [mul_div_cancel₀ _ (hPrice true).ne']
  apply le_antisymm
  · obtain ⟨y, hy, hyvalue⟩ := greatest.1
    rw [← hyvalue]
    let cutoff := w true / price true
    have hcut : 0 ≤ cutoff := div_nonneg hLong (hPrice true).le
    have hzero : w false - cutoff * price false ≤ 0 := by
      rw [hShort]
      linarith [mul_nonneg hcut (hPrice false).le]
    have heq : w true - cutoff * price true = 0 := by
      rw [show cutoff * price true = w true from div_mul_cancel₀ _ (hPrice true).ne', sub_self]
    apply (fractionalProfit_le_dual hcut hy).trans_eq
    rw [dualProfit, Fintype.sum_bool, heq, max_eq_left hzero, max_self, add_zero, add_zero]
    dsimp [cutoff]
    ring
  · apply greatest.2
    refine ⟨x, hx, ?_⟩
    rw [Fintype.sum_bool]
    simp [x]

private theorem budget_formula (price : Bool → ℝ) {b : ℝ} (hb : 0 ≤ b)
    (hPrice : ∀ c, 0 < price c) (hFits : b ≤ price true) :
    table.budgetFloor price b =
      (⟨11 + 2 * (b / price true), 2 - 2 * (b / price true),
        8 / 3 - 8 / 3 * (b / price true)⟩ : Totals ℝ).bound := by
  have hg := fractional_long table.gain price hb hPrice (gain false) (by rw [gain]; norm_num) hFits
  have hm := fractional_long table.margin price hb hPrice (coefficients false).2.2.1
    (by rw [(coefficients true).2.2.1]; norm_num) hFits
  have hd := fractional_long table.distortion price hb hPrice (coefficients false).2.2.2
    (by rw [(coefficients true).2.2.2]; norm_num) hFits
  rw [PageTable.budgetFloor, hg, hm, hd, PageTable.relaxedTotals, initial_mass,
    Fintype.sum_bool, Fintype.sum_bool, gain true, (coefficients true).2.2.1,
    (coefficients false).2.2.1, (coefficients true).2.2.2, (coefficients false).2.2.2]
  norm_num

/-- At a price of one per row, the allowance buys one quarter of the long page. -/
theorem two_row_floor : table.budgetFloor rowPrice 2 = 173 / 299 := by
  have hprice (c : Bool) : 0 < rowPrice c := by
    unfold rowPrice
    exact_mod_cast (pages c).rows_pos
  rw [budget_formula rowPrice (by norm_num) hprice (by change (2 : ℝ) ≤ 8; norm_num)]
  norm_num [Totals.bound_eq, rowPrice, pages, symmetric]

/-- An allowance of one whole page can spend its entire choice on the long page. -/
theorem one_page_floor : table.countFloor 1 = 0 := by
  rw [← PageTable.budgetFloor_unitPrice]
  rw [budget_formula (fun _ ↦ 1) (by norm_num) (by intros; norm_num) (by norm_num)]
  norm_num [Totals.bound_eq]

/-- The certificate cannot accept any set affordable at two rows and tolerance 1/20. -/
theorem two_row_reject (opened : Finset Bool) (hbill : (∑ c ∈ opened, rowPrice c) ≤ 2) :
    1 / 20 < (table.totals opened).bound := by
  have hv : table.Valid := tableOfPages_valid pages suffix.exactMass 1 (by norm_num)
    (show 0 < table.initialMass by rw [initial_mass]; norm_num)
  have hprice (c : Bool) : 0 < rowPrice c := by
    unfold rowPrice
    exact_mod_cast (pages c).rows_pos
  have h := table.budgetFloor_le_bound hv rowPrice hprice (by norm_num : (0 : ℝ) ≤ 2) opened hbill
  rw [two_row_floor] at h
  exact lt_of_lt_of_le (by norm_num) h

/-- Both readers return one, so the true error vanishes for every open set. -/
theorem zero_error (opened : Finset Bool) :
    ‖denseOutput pages suffix.exactMass suffix.exactValue -
      mixedOutput pages opened suffix.exactMass suffix.exactValue‖ = 0 := by
  have hv (c : Bool) (i : Fin (pages c).rows) : (pages c).value i = 1 := by cases c <;> rfl
  obtain ⟨hfull, hmixed⟩ := constant_outputs pages opened 1 suffix.exactMass_pos hv
  simp only [suffix_mass_value.2, hfull, hmixed, sub_self, norm_zero]

end KVReads.RefineKV.Example

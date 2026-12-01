module

public import KVReads.RefineKV.ReadBudget.CountFloor
public import KVReads.RefineKV.ReadBudget.Fractional
import Mathlib.Tactic

/-! The order-independent lower bound with positive additive prices. -/

@[expose] public section

open scoped BigOperators

namespace KVReads.RefineKV

private theorem greedyProfit_unitPrice {Page : Type*} (w : Page → ℝ) (pages : List Page) (k : ℕ) :
    greedyProfit w (fun _ => 1) pages (k : ℝ) = ((pages.take k).map w).sum := by
  induction pages generalizing k with
  | nil => simp [greedyProfit]
  | cons p rest ih =>
    cases k with
    | zero => norm_num [greedyProfit]
    | succ k =>
      have hk : (1 : ℝ) ≤ ((k + 1 : ℕ) : ℝ) := by
        exact_mod_cast (Nat.succ_pos k)
      rw [greedyProfit, ite_eq_left hk]
      simp only [Nat.cast_succ, add_sub_cancel_right, List.take_succ_cons, List.map_cons,
        List.sum_cons, ih]

variable {Page : Type*} [Fintype Page] [DecidableEq Page]

namespace PageTable

private theorem wholePages_le_fractionalValue (w price : Page → ℝ)
    {b : ℝ} (hb : 0 ≤ b) (hPrice : ∀ p, 0 < price p) (hw : ∀ p, 0 ≤ w p)
    (opened : Finset Page) (hBill : (∑ p ∈ opened, price p) ≤ b) :
    (∑ p ∈ opened, w p) ≤ fractionalValue Finset.univ w price b := by
  let x : Page → ℝ := fun p => if p ∈ opened then 1 else 0
  have hSum (f : Page → ℝ) : (∑ p, f p * x p) = ∑ p ∈ opened, f p := by
    simp only [x, mul_ite, mul_one, mul_zero, Finset.sum_ite_mem, Finset.univ_inter]
  have hFeasible : FractionalFeasible Finset.univ price b x := by
    constructor
    · intro p _
      dsimp [x]
      split <;> norm_num
    · rwa [hSum price]
  apply (fractionalValue_isGreatest Finset.univ w price hb (fun p _ => hPrice p)
    (fun p _ => hw p)).2
  exact ⟨x, hFeasible, hSum w⟩

private theorem fractionalValue_le_total (w price : Page → ℝ)
    {b : ℝ} (hb : 0 ≤ b) (hPrice : ∀ p, 0 < price p) (hw : ∀ p, 0 ≤ w p) :
    fractionalValue Finset.univ w price b ≤ ∑ p, w p := by
  obtain ⟨x, hx, hSum⟩ :=
    (fractionalValue_isGreatest Finset.univ w price hb (fun p _ => hPrice p)
      (fun p _ => hw p)).1
  rw [← hSum]
  exact Finset.sum_le_sum fun p hp => by
    simpa only [mul_one] using mul_le_mul_of_nonneg_left (hx.1 p hp).2 (hw p)

/-- The unequal-price lower bound for positive additive page prices. -/
noncomputable def budgetFloor (a : PageTable Page) (price : Page → ℝ) (b : ℝ) : ℝ :=
  (a.relaxedTotals
    (fractionalValue Finset.univ a.gain price b)
    (fractionalValue Finset.univ a.margin price b)
    (fractionalValue Finset.univ a.distortion price b)).bound

theorem budgetFloor_le_bound (a : PageTable Page) (h : a.Valid) (price : Page → ℝ)
    (hPrice : ∀ p, 0 < price p) {b : ℝ} (hb : 0 ≤ b)
    (opened : Finset Page) (hBill : (∑ p ∈ opened, price p) ≤ b) :
    a.budgetFloor price b ≤ (a.totals opened).bound := by
  apply a.relaxedBound_le h opened
  · exact wholePages_le_fractionalValue _ price hb hPrice h.gain_nonneg opened hBill
  · exact wholePages_le_fractionalValue _ price hb hPrice h.margin_nonneg opened hBill
  · exact wholePages_le_fractionalValue _ price hb hPrice h.distortion_nonneg opened hBill
  · exact fractionalValue_le_total _ price hb hPrice h.margin_nonneg
  · exact fractionalValue_le_total _ price hb hPrice h.distortion_nonneg

/-- An integer budget with unit prices gives precisely the sorted count bound. -/
theorem budgetFloor_unitPrice (a : PageTable Page) (k : ℕ) :
    a.budgetFloor (fun _ => 1) (k : ℝ) = a.countFloor k := by
  have hexact (w : Page → ℝ) : fractionalValue Finset.univ w (fun _ => 1) (k : ℝ) =
      topSum w k := by
    unfold fractionalValue topSum topPages
    simp only [div_one, greedyProfit_unitPrice]
    exact sum_map_pages w _ (rankedPages_nodup _ w).take
  rw [budgetFloor, countFloor, hexact, hexact, hexact]

end PageTable

/-- A failing head rejects a shared open set within the additive budget.
The open set is charged once at the common price vector. -/
theorem sharedBudgetFloor_reject {Head : Type*} (a : Head → PageTable Page)
    (h : ∀ i, (a i).Valid) (price : Page → ℝ) (hPrice : ∀ p, 0 < price p)
    {b : ℝ} (hb : 0 ≤ b) (opened : Finset Page)
    (hBill : (∑ p ∈ opened, price p) ≤ b) {tolerance : ℝ}
    (hReject : ∃ i, tolerance < (a i).budgetFloor price b) :
    ∃ i, tolerance < ((a i).totals opened).bound := by
  obtain ⟨i, hi⟩ := hReject
  exact ⟨i, hi.trans_le ((a i).budgetFloor_le_bound (h i) price hPrice hb opened hBill)⟩

end KVReads.RefineKV

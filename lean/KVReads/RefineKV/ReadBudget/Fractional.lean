module

public import KVReads.RefineKV.ReadBudget.Ranked
public import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic

/-! Fractional page allocation, with a certificate at the greedy cutoff. -/

@[expose] public section

open scoped BigOperators

namespace KVReads.RefineKV

variable {Page : Type*}

def greedyProfit {R : Type*} [Zero R] [Add R] [Sub R] [Mul R] [Div R] [LE R]
    [DecidableLE R] (w price : Page → R) : List Page → R → R
  | [], _ => 0
  | p :: rest, budget =>
    if price p ≤ budget then w p + greedyProfit w price rest (budget - price p)
    else w p * (budget / price p)

def FractionalFeasible (pages : Finset Page) (price : Page → ℝ) (b : ℝ)
    (x : Page → ℝ) : Prop :=
  (∀ p ∈ pages, 0 ≤ x p ∧ x p ≤ 1) ∧ (∑ p ∈ pages, price p * x p) ≤ b

noncomputable def dualProfit (pages : Finset Page) (w price : Page → ℝ)
    (b cutoff : ℝ) : ℝ :=
  cutoff * b + ∑ p ∈ pages, max 0 (w p - cutoff * price p)

/-- A single nonnegative multiplier bounds the profit of every feasible
fractional allocation. -/
theorem fractionalProfit_le_dual {pages : Finset Page} {w price x : Page → ℝ}
    {b cutoff : ℝ} (hCutoff : 0 ≤ cutoff) (hx : FractionalFeasible pages price b x) :
    (∑ p ∈ pages, w p * x p) ≤ dualProfit pages w price b cutoff := by
  rcases hx with ⟨hx, hBudget⟩
  calc
    _ = ∑ p ∈ pages, (cutoff * (price p * x p) + (w p - cutoff * price p) * x p) :=
      Finset.sum_congr rfl fun p _ => by ring
    _ ≤ ∑ p ∈ pages, (cutoff * (price p * x p) + max 0 (w p - cutoff * price p)) := by
      apply Finset.sum_le_sum
      intro p hp
      apply add_le_add_right
      by_cases h : 0 ≤ w p - cutoff * price p
      · rw [max_eq_right h]
        simpa only [mul_one] using mul_le_mul_of_nonneg_left (hx p hp).2 h
      · rw [max_eq_left (le_of_not_ge h)]
        exact mul_nonpos_of_nonpos_of_nonneg (le_of_not_ge h) (hx p hp).1
    _ = cutoff * (∑ p ∈ pages, price p * x p) + ∑ p ∈ pages, max 0 (w p - cutoff * price p) := by
      rw [Finset.sum_add_distrib, Finset.mul_sum]
    _ ≤ _ := add_le_add_left (mul_le_mul_of_nonneg_left hBudget hCutoff) _

variable [DecidableEq Page]

private theorem sum_weighted_update {pages : Finset Page} {p : Page}
    (hp : p ∉ pages) (w x : Page → ℝ) (v : ℝ) :
    (∑ q ∈ insert p pages, w q * Function.update x p v q) =
      w p * v + ∑ q ∈ pages, w q * x q := by
  rw [Finset.sum_insert hp, Function.update_self]
  congr 1
  exact Finset.sum_congr rfl fun q hq => by
    have hqp : q ≠ p := fun h => hp (h ▸ hq)
    rw [Function.update_of_ne hqp]

/-- Greedy evaluation has both an attaining allocation and a matching dual
price. Any nonnegative upper bound on all page ratios also bounds that price. -/
theorem greedyProfit_witness (w price : Page → ℝ) (l : List Page)
    (hDistinct : l.Nodup)
    (hOrder : l.Pairwise (fun p q => w q / price q ≤ w p / price p))
    (hPrice : ∀ p ∈ l, 0 < price p) (hWeight : ∀ p ∈ l, 0 ≤ w p)
    {b : ℝ} (hb : 0 ≤ b) :
    ∃ (x : Page → ℝ) (cutoff : ℝ),
      FractionalFeasible l.toFinset price b x ∧ 0 ≤ cutoff ∧
      (∑ p ∈ l.toFinset, w p * x p) = greedyProfit w price l b ∧
      greedyProfit w price l b = dualProfit l.toFinset w price b cutoff ∧
      (∀ cap : ℝ, 0 ≤ cap → (∀ p ∈ l, w p / price p ≤ cap) → cutoff ≤ cap) := by
  induction l generalizing b with
  | nil =>
    refine ⟨fun _ => 0, 0, ?_, le_rfl, ?_, ?_, fun _ h _ => h⟩
    · simp [FractionalFeasible, hb]
    · simp [greedyProfit]
    · simp [greedyProfit, dualProfit]
  | cons p l ih =>
    obtain ⟨hp, hdl⟩ := List.nodup_cons.mp hDistinct
    obtain ⟨hr, hrl⟩ := List.pairwise_cons.mp hOrder
    have hp' : p ∉ l.toFinset := by simpa using hp
    have hcp : 0 < price p := hPrice p (by simp)
    have hwp : 0 ≤ w p := hWeight p (by simp)
    have hPrice' : ∀ q ∈ l, 0 < price q := fun q hq => hPrice q (List.mem_cons_of_mem p hq)
    have hWeight' : ∀ q ∈ l, 0 ≤ w q := fun q hq => hWeight q (List.mem_cons_of_mem p hq)
    by_cases hFits : price p ≤ b
    · obtain ⟨x, cutoff, ⟨hxRange, hxBudget⟩, hCutoff, hxProfit, hDual, hCutoffCap⟩ :=
        ih hdl hrl hPrice' hWeight' (sub_nonneg.mpr hFits)
      have hHeadRatio : cutoff ≤ w p / price p :=
        hCutoffCap _ (div_nonneg hwp hcp.le) hr
      have hHeadMargin : 0 ≤ w p - cutoff * price p :=
        sub_nonneg.mpr ((le_div_iff₀ hcp).mp hHeadRatio)
      have hGrow : greedyProfit w price (p :: l) b =
          w p + greedyProfit w price l (b - price p) := by
        rw [greedyProfit, ite_eq_left hFits]
      refine ⟨Function.update x p 1, cutoff, ?_, hCutoff, ?_, ?_, ?_⟩
      · rw [List.toFinset_cons]
        constructor
        · intro q hq
          rcases Finset.mem_insert.mp hq with rfl | hq
          · simp
          · have hqp : q ≠ p := fun h => hp' (h ▸ hq)
            rw [Function.update_of_ne hqp]
            exact hxRange q hq
        · rw [sum_weighted_update hp', mul_one]
          linarith
      · rw [List.toFinset_cons, sum_weighted_update hp', mul_one, hxProfit, hGrow]
      · rw [hGrow, hDual, List.toFinset_cons, dualProfit, dualProfit,
          Finset.sum_insert hp', max_eq_right hHeadMargin]
        ring
      · intro cap hCap hAll
        exact hCutoffCap cap hCap fun q hq => hAll q (List.mem_cons_of_mem p hq)
    · let cutoff := w p / price p
      let f := b / price p
      have hf₀ : 0 ≤ f := div_nonneg hb hcp.le
      have hf₁ : f ≤ 1 := (div_le_iff₀ hcp).mpr (by linarith)
      have hCutoff : 0 ≤ cutoff := div_nonneg hwp hcp.le
      have hTail : ∀ q ∈ (p :: l), w q ≤ cutoff * price q := by
        intro q hq
        apply (div_le_iff₀ (hPrice q hq)).mp
        rcases List.mem_cons.mp hq with rfl | hq
        · exact le_rfl
        · exact hr q hq
      have hDualTerms :
          (∑ q ∈ (p :: l).toFinset, max 0 (w q - cutoff * price q)) = 0 :=
        Finset.sum_eq_zero fun q hq =>
          max_eq_left (sub_nonpos.mpr (hTail q (List.mem_toFinset.mp hq)))
      have hProfit : greedyProfit w price (p :: l) b = w p * f := by
        rw [greedyProfit, ite_eq_right hFits]
      refine ⟨Function.update (fun _ => 0) p f, cutoff, ?_, hCutoff, ?_, ?_, ?_⟩
      · rw [List.toFinset_cons]
        constructor
        · intro q hq
          rcases Finset.mem_insert.mp hq with rfl | hq
          · simpa only [Function.update_self] using And.intro hf₀ hf₁
          · have hqp : q ≠ p := fun h => hp' (h ▸ hq)
            rw [Function.update_of_ne hqp]
            exact ⟨le_rfl, zero_le_one⟩
        · rw [sum_weighted_update hp']
          simp only [mul_zero, Finset.sum_const_zero, add_zero, f]
          field_simp
          exact le_rfl
      · rw [List.toFinset_cons, sum_weighted_update hp', hProfit]
        simp
      · rw [hProfit, dualProfit, hDualTerms, add_zero]
        unfold cutoff f
        ring
      · intro cap _ hAll
        exact hAll p (by simp)

/-- The optimum in the manuscript, computed by descending profit per byte. -/
noncomputable def fractionalValue (pages : Finset Page) (w price : Page → ℝ) (b : ℝ) : ℝ :=
  greedyProfit w price (rankedPages pages fun p => w p / price p) b

/-- The fractional maximum exists, and the greedy routine computes it. -/
theorem fractionalValue_isGreatest (pages : Finset Page) (w price : Page → ℝ)
    {b : ℝ} (hb : 0 ≤ b) (hPrice : ∀ p ∈ pages, 0 < price p)
    (hWeight : ∀ p ∈ pages, 0 ≤ w p) :
    IsGreatest {y | ∃ x, FractionalFeasible pages price b x ∧
      (∑ p ∈ pages, w p * x p) = y} (fractionalValue pages w price b) := by
  let ratio : Page → ℝ := fun p => w p / price p
  let l := rankedPages pages ratio
  have hMem {p : Page} (hp : p ∈ l) : p ∈ pages := by
    rw [← rankedPages_toFinset pages ratio]
    exact List.mem_toFinset.mpr hp
  obtain ⟨x, cutoff, hf, hCutoff, hValue, hDual, _⟩ :=
    greedyProfit_witness w price l (rankedPages_nodup pages ratio)
      (rankedPages_pairwise pages ratio) (fun p hp => hPrice p (hMem hp))
      (fun p hp => hWeight p (hMem hp)) hb
  have hEq : l.toFinset = pages := rankedPages_toFinset pages ratio
  rw [hEq] at hf hValue hDual
  refine ⟨⟨x, hf, hValue⟩, ?_⟩
  rintro y ⟨x', hx', rfl⟩
  exact (fractionalProfit_le_dual hCutoff hx').trans_eq hDual.symm

end KVReads.RefineKV

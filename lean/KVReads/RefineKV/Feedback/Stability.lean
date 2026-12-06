module

public import KVReads.RefineKV.Feedback.Selection.Index
import Mathlib.Data.Finset.Interval
import Mathlib.Tactic

/-!
The corrected stability bound for fixed heads and nested opened sets.
PageTable retains the fixed coefficients of every ID. The algebraic comparison
therefore holds for every ID, and describes a selection score on the survivors.
-/

@[expose] public section

namespace KVReads.RefineKV.Feedback.Stability

open Selection

variable {Page : Type*} [Fintype Page] [DecidableEq Page]

/-- The old and new denominators lie in a common positive interval. -/
theorem denominator_order {a : PageTable Page} (ha : a.Valid) {S S' : Finset Page}
    (hS : S ⊆ S') :
    let old := a.totals S
    let next := a.totals S'
    0 < old.mass ∧ old.mass ≤ next.mass ∧ next.mass ≤ next.mass + next.margin ∧
      next.mass + next.margin ≤ old.mass + old.margin := by
  have ht : Antitone (fun U => (a.totals U).mass + (a.totals U).margin) :=
    Finset.antitone_iff_forall_insert_le.mpr fun U _ hp => PageTable.totalMass_insert_le ha U hp
  exact ⟨PageTable.totals_mass_pos ha S, (PageTable.totals_order_of_subset ha hS).1,
    le_add_of_nonneg_right (Finset.sum_nonneg fun p _ => ha.margin_nonneg p), ht hS⟩

/-- Apply this in both directions to each term. The numerator can vanish. -/
private theorem scaled_term_le {x L U a b c : ℝ} (hx : 0 ≤ x) (hL : 0 < L)
    (ha : L ≤ a) (hb : L ≤ b) (hb' : b ≤ U) (hc : 0 ≤ c) (hscale : c * U ≤ L) :
    c * (x / a) ≤ x / b := by
  rw [← mul_div_assoc, div_le_div_iff₀ (hL.trans_le ha) (hL.trans_le hb)]
  calc
    c * x * b = x * (c * b) := by ring
    _ ≤ x * a :=
      mul_le_mul_of_nonneg_left (((mul_le_mul_of_nonneg_left hb' hc).trans hscale).trans ha) hx

theorem headRisk_bounds {a : PageTable Page} (ha : a.Valid) {S S' : Finset Page}
    (hS : S ⊆ S') {τ : ℝ} (hτ : 0 ≤ τ ∧ τ < 1)
    (hmargin : (a.totals S).margin / ((a.totals S).mass + (a.totals S).margin) ≤ τ)
    (p : Page) :
    let old := (a.totals S).pageRisk (a.margin p) (a.distortion p)
    let next := (a.totals S').pageRisk (a.margin p) (a.distortion p)
    (1 - τ) * old ≤ next ∧ (1 - τ) * next ≤ old := by
  obtain ⟨hz, hzz, hzt, htt⟩ := denominator_order ha hS
  have hZT := (hzz.trans hzt).trans htt
  have hc : 0 ≤ 1 - τ := (sub_pos.mpr hτ.2).le
  have hscale : (1 - τ) * ((a.totals S).mass + (a.totals S).margin) ≤ (a.totals S).mass := by
    have hm := (div_le_iff₀ (hz.trans_le hZT)).mp hmargin
    linarith
  dsimp only [Totals.pageRisk]
  rw [mul_add, mul_add]
  constructor
  · exact add_le_add
      (scaled_term_le (ha.margin_nonneg p) hz hZT (hzz.trans hzt) htt hc hscale)
      (scaled_term_le (ha.distortion_nonneg p) hz le_rfl hzz (hzt.trans htt) hc hscale)
  · exact add_le_add
      (scaled_term_le (ha.margin_nonneg p) hz (hzz.trans hzt) hZT le_rfl hc hscale)
      (scaled_term_le (ha.distortion_nonneg p) hz hzz le_rfl hZT hc hscale)

variable {Head : Type*} [Fintype Head] [Nonempty Head]

/-- The same shared score as in planar selection, specialized to valid page
tables and their retained mixed totals. -/
noncomputable def risk (a : Head → PageTable Page) (S : Finset Page) (p : Page) : ℝ :=
  sharedRisk (fun h q => ((a h).margin q, (a h).distortion q)) (fun h => (a h).totals S) p

private theorem scaled_sup_le {f g : Head → ℝ} {c : ℝ} (hfg : ∀ h, c * f h ≤ g h) :
    c * Finset.univ.sup' Finset.univ_nonempty f ≤ Finset.univ.sup' Finset.univ_nonempty g := by
  obtain ⟨h, hh, he⟩ := Finset.exists_mem_eq_sup' Finset.univ_nonempty f
  rw [he]
  exact (hfg h).trans (Finset.le_sup' g hh)

variable {a : Head → PageTable Page} (ha : ∀ h, (a h).Valid)
  {S S' : Finset Page} (hS : S ⊆ S') {τ : ℝ} (hτ : 0 ≤ τ ∧ τ < 1)
  (hm : ∀ h, ((a h).totals S).margin / (((a h).totals S).mass + ((a h).totals S).margin) ≤ τ)

include ha hS hτ hm in
theorem sharedRisk_scaled (p : Page) :
    (1 - τ) * risk a S p ≤ risk a S' p ∧ (1 - τ) * risk a S' p ≤ risk a S p := by
  exact ⟨scaled_sup_le (fun h => (headRisk_bounds (ha h) hS hτ (hm h) p).1),
    scaled_sup_le (fun h => (headRisk_bounds (ha h) hS hτ (hm h) p).2)⟩

include ha hS hτ hm in
theorem sharedRisk_bounds (p : Page) :
    (1 - τ) * risk a S p ≤ risk a S' p ∧ risk a S' p ≤ (1 - τ)⁻¹ * risk a S p := by
  obtain ⟨hl, hu⟩ := sharedRisk_scaled ha hS hτ hm p
  exact ⟨hl, (le_inv_mul_iff₀ (sub_pos.mpr hτ.2)).mpr hu⟩

include ha hS hτ hm in
theorem zero_iff (p : Page) : risk a S' p = 0 ↔ risk a S p = 0 := by
  obtain ⟨hl, hu⟩ := sharedRisk_scaled ha hS hτ hm p
  have hc : 0 < 1 - τ := sub_pos.mpr hτ.2
  constructor <;> intro h <;> rw [h] at hl hu <;> nlinarith

/-- The gap condition divides by neither score. -/
theorem gap_iff {τ x y : ℝ} (hτ : 0 ≤ τ ∧ τ < 1) :
    y < (1 - τ) ^ 2 * x ↔ ((1 - τ) ^ 2)⁻¹ * y < x := by
  exact (inv_mul_lt_iff₀ (sq_pos_of_pos (sub_pos.mpr hτ.2))).symm

include ha hS hτ hm in
theorem strict_order_preserved {p q : Page}
    (hgap : risk a S q < (1 - τ) ^ 2 * risk a S p) :
    risk a S q < risk a S p ∧ risk a S' q < risk a S' p := by
  have hc : 0 < 1 - τ := sub_pos.mpr hτ.2
  have hlt (U : Finset Page) (hU : S ⊆ U) : risk a U q < risk a U p := by
    apply (mul_lt_mul_iff_right₀ hc).mp
    calc
      (1 - τ) * risk a U q ≤ risk a S q := (sharedRisk_scaled ha hU hτ hm q).2
      _ < (1 - τ) ^ 2 * risk a S p := hgap
      _ = (1 - τ) * ((1 - τ) * risk a S p) := by ring
      _ ≤ (1 - τ) * risk a U p :=
        mul_le_mul_of_nonneg_left (sharedRisk_scaled ha hU hτ hm p).1 hc.le
  exact ⟨hlt S le_rfl, hlt S' hS⟩

include ha hS in
/-- At the ideal five-percent guard the exact inverse-square threshold is
1600 / 1521. This implication includes a zero smaller score. -/
theorem guard_order_preserved {p q : Page} (hg : ∀ h, ((a h).totals S).bound ≤ 1 / 20)
    (hgap : 1600 * risk a S q < 1521 * risk a S p) :
    risk a S q < risk a S p ∧ risk a S' q < risk a S' p := by
  apply strict_order_preserved ha hS (τ := 1 / 40) (by norm_num)
  · intro h
    have hhead := hg h
    rw [Totals.bound_eq] at hhead
    have hz := PageTable.totals_mass_pos (ha h) S
    have hd : 0 ≤ ((a h).totals S).distortion :=
      Finset.sum_nonneg fun i _ => (ha h).distortion_nonneg i
    linarith only [hhead, div_nonneg hd hz.le]
  · linarith only [hgap]

end KVReads.RefineKV.Feedback.Stability

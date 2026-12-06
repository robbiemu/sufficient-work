module

public import KVReads.RefineKV.Feedback.Passing.Totals
import Mathlib.Tactic

/-! Necessity in the passing-set lemma. Any one light head enforces both conditions. -/

@[expose] public section

namespace KVReads.RefineKV.Feedback

/-- Discarding the nonnegative distortion term leaves the necessary inequality 39 M ≤ Z. -/
theorem margin_le_of_pass {t : PageTable PageId} (hv : t.Valid) {S : Finset PageId}
    (hp : (t.totals S).bound ≤ 1 / 20) :
    39 * (t.totals S).margin ≤ (t.totals S).mass := by
  have hZ := PageTable.totals_mass_pos hv S
  have hM : 0 ≤ (t.totals S).margin := Finset.sum_nonneg fun p _ => hv.margin_nonneg p
  have hD : 0 ≤ (t.totals S).distortion := Finset.sum_nonneg fun p _ => hv.distortion_nonneg p
  rw [Totals.bound_eq] at hp
  have ht : (t.totals S).margin / ((t.totals S).mass + (t.totals S).margin) ≤ 1 / 40 := by
    linarith only [hp, div_nonneg hD hZ.le]
  linarith only [(div_le_iff₀ (add_pos_of_pos_of_nonneg hZ hM)).mp ht]

theorem enough_of_light_pass {c : Coefficients} (hc : CoefficientBounds c)
    {w : Fin 4} {h : Fin 6} (hl : blockOf h = w) {S : Finset PageId}
    (hp : ((table c w h).totals S).bound ≤ 1 / 20) : enough w S := by
  have hv := table_valid hc w h
  have h39 := margin_le_of_pass hv hp
  -- Even the dense mass is less than 315 n.
  have hZ : ((table c w h).totals S).mass < 315 * c.n := by
    refine (PageTable.totals_order_of_subset hv (Finset.subset_univ S)).1.trans_lt ?_
    rw [totals_of_common_subset c w h (Finset.subset_univ common)]
    simp only [ite_eq_left hl, Finset.univ_inter, card_target, Nat.cast_ofNat, afterCommon]
    linarith only [hc.L_upper]
  -- One closed common page would already contribute m > 10 n.
  have hA : common ⊆ S := by
    intro p ha
    by_contra hs
    have hclosed : p ∈ Finset.univ \ S := by simp [hs]
    have hm : (table c w h).margin p ≤ ((table c w h).totals S).margin :=
      Finset.single_le_sum (fun q _ => hv.margin_nonneg q) hclosed
    have hb := Finset.disjoint_left.mp (disjoint_common_target (blockOf h)) ha
    have heq : (table c w h).margin p = c.m := by simp [table, blockValue_eq, ha, hb]
    rw [heq] at hm
    linarith only [hm, h39, hZ, hc.m_lower, hc.n_pos]
  -- With A open, Z + M is the dense mass. Eight closed B pages would force 320 n ≤ Z + M.
  refine ⟨hA, ?_⟩
  rw [totals_of_common_subset c w h hA, ite_eq_left hl, hl] at h39
  dsimp [afterCommon] at h39
  by_contra hsmall
  have h56 : ((S ∩ target w).card : ℝ) ≤ 56 := by
    exact_mod_cast (show (S ∩ target w).card ≤ 56 by omega)
  nlinarith only [h39, hc.L_upper, hc.n_pos, mul_le_mul_of_nonneg_right h56 hc.n_pos.le]

end KVReads.RefineKV.Feedback

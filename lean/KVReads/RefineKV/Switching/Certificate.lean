module

public import KVReads.RefineKV.Switching.Certificate.Table
import Mathlib.Tactic

/-! The exact passing sets for the separation from initial-list switching. -/

@[expose] public section

namespace KVReads.RefineKV.Switching

/-- Discarding the nonnegative distortion leaves the necessary inequality 39 M ≤ Z. -/
private theorem margin_le_of_pass {t : PageTable PageId} (hv : t.Valid) {S : Finset PageId}
    (hp : (t.totals S).bound ≤ 1 / 20) :
    39 * (t.totals S).margin ≤ (t.totals S).mass := by
  have hZ := PageTable.totals_mass_pos hv S
  have hM : 0 ≤ (t.totals S).margin := Finset.sum_nonneg fun p _ => hv.margin_nonneg p
  have hD : 0 ≤ (t.totals S).distortion := Finset.sum_nonneg fun p _ => hv.distortion_nonneg p
  rw [Totals.bound_eq] at hp
  have ht : (t.totals S).margin / ((t.totals S).mass + (t.totals S).margin) ≤ 1 / 40 := by
    linarith only [hp, div_nonneg hD hZ.le]
  linarith only [(div_le_iff₀ (add_pos_of_pos_of_nonneg hZ hM)).mp ht]

theorem enough_of_light_pass {w : Fin 4} {h : Fin 6} (hl : blockOf h = w)
    {S : Finset PageId} (hp : ((table w h).totals S).bound ≤ 1 / 20) : enough w S := by
  have hv := table_valid w h
  have h39 := margin_le_of_pass hv hp
  -- A single missing A page would exceed the margin allowed even at dense mass.
  have hZ : ((table w h).totals S).mass < 39 * m := by
    refine (PageTable.totals_order_of_subset hv (Finset.subset_univ S)).1.trans_lt ?_
    rw [totals_of_common_subset w h (Finset.subset_univ common)]
    simpa [hl, afterCommon] using light_dense_upper.1
  have hA : common ⊆ S := by
    intro p ha
    by_contra hs
    have hclosed : p ∈ Finset.univ \ S := by simp [hs]
    have hm : (table w h).margin p ≤ ((table w h).totals S).margin :=
      Finset.single_le_sum (fun q _ => hv.margin_nonneg q) hclosed
    have hb := Finset.disjoint_left.mp (disjoint_common_target (blockOf h)) ha
    have hc := Finset.disjoint_left.mp disjoint_common_decoys ha
    have heq : (table w h).margin p = m := by simp [table, blockValue_eq, ha, hb, hc]
    rw [heq] at hm
    linarith only [hm, h39, hZ]
  -- With A open, Z + M is the dense mass. Six closed targets force 40 M ≥ 240 n.
  refine ⟨hA, ?_⟩
  rw [totals_of_common_subset w h hA, ite_eq_left hl, hl] at h39
  dsimp [afterCommon] at h39
  by_contra hsmall
  have h58 : ((S ∩ target w).card : ℝ) ≤ 58 := by
    exact_mod_cast (show (S ∩ target w).card ≤ 58 by omega)
  have h96 : ((S ∩ decoys).card : ℝ) ≤ 96 := by
    exact_mod_cast (show (S ∩ decoys).card ≤ 96 from
      (Finset.card_le_card Finset.inter_subset_right).trans_eq card_decoys)
  have hn : 0 ≤ n := by linarith only [target_bounds.1]
  have hc : 0 ≤ c := by linarith only [decoy_bounds.1]
  nlinarith only [h39, light_dense_upper.2, mul_le_mul_of_nonneg_right h58 hn,
    mul_le_mul_of_nonneg_right h96 hc]

/-- After A, keep all of C closed and open k matching target pages. -/
private theorem bound_without_decoys (z k : ℝ) :
    (afterCommon z k 0).bound =
      2 * (((64 - k) * n + 96 * c) / (z + 64 * n + 96 * c) +
        ((64 - k) * b + 96 * f) / (z + k * n)) := by
  rw [Totals.bound_eq]
  simp only [afterCommon, zero_mul, add_zero, sub_zero]
  rw [show z + k * n + ((64 - k) * n + 96 * c) = z + 64 * n + 96 * c by ring]

private theorem light_at_59 : (afterCommon L 59 0).bound < 1 / 20 := by
  have hm := common_bounds.1
  obtain ⟨hn, hn', _, hb'⟩ := target_bounds
  obtain ⟨hc, hc', _, hf'⟩ := decoy_bounds
  rw [bound_without_decoys, L]
  calc
    _ ≤ (2 : ℝ) * ((5 * 4549 + 96 * 9) / (16385 + 10 * 77455 + 64 * 4548) +
        (5 * 2 + 96 * 11) / (16385 + 10 * 77455 + 59 * 4548)) := by
        gcongr 2 * (?_ / ?_ + ?_ / ?_) <;> linarith
    _ < 1 / 20 := by norm_num

/-- A heavy head passes without any B or C openings. -/
private theorem heavy_at_0 : (afterCommon U 0 0).bound < 1 / 20 := by
  have hm := common_bounds.1
  obtain ⟨hn, hn', _, hb'⟩ := target_bounds
  obtain ⟨hc, hc', _, hf'⟩ := decoy_bounds
  rw [bound_without_decoys, U]
  calc
    _ ≤ (2 : ℝ) * ((64 * 4549 + 96 * 9) / (16385 + 160 * 77455 + 64 * 4548) +
        (64 * 2 + 96 * 11) / (16385 + 160 * 77455)) := by
        gcongr 2 * (?_ / ?_ + ?_ / ?_) <;> linarith
    _ < 1 / 20 := by norm_num

theorem light_passes {w : Fin 4} {h : Fin 6} (hl : blockOf h = w)
    {S : Finset PageId} (hs : enough w S) :
    ((table w h).totals S).bound < 1 / 20 := by
  obtain ⟨R, hR, h59⟩ := Finset.exists_subset_card_eq hs.2
  have hsub : common ∪ R ⊆ S := Finset.union_subset hs.1 (hR.trans Finset.inter_subset_left)
  have hR' : R ⊆ target w := hR.trans Finset.inter_subset_right
  have htarget : (common ∪ R) ∩ target w = R := by
    rw [Finset.union_inter_distrib_right,
      Finset.disjoint_iff_inter_eq_empty.mp (disjoint_common_target w), Finset.empty_union,
      Finset.inter_eq_left.mpr hR']
  have hdecoys : (common ∪ R) ∩ decoys = ∅ := by
    rw [Finset.union_inter_distrib_right,
      Finset.disjoint_iff_inter_eq_empty.mp disjoint_common_decoys, Finset.empty_union]
    exact Finset.disjoint_iff_inter_eq_empty.mp ((disjoint_decoys_target w).symm.mono_left hR')
  refine (PageTable.bound_antitone (table_valid w h) hsub).trans_lt ?_
  rw [totals_of_common_subset w h Finset.subset_union_left, ite_eq_left hl, hl, htarget, h59,
    hdecoys, Finset.card_empty, Nat.cast_zero]
  exact light_at_59

theorem heavy_passes {w : Fin 4} {h : Fin 6} (hh : blockOf h ≠ w)
    {S : Finset PageId} (hA : common ⊆ S) :
    ((table w h).totals S).bound < 1 / 20 := by
  refine (PageTable.bound_antitone (table_valid w h) hA).trans_lt ?_
  simpa [totals_common, hh, afterCommon] using heavy_at_0

/-- Passing requires exactly the coverage of A and B_w specified by enough.
Opening any of C is optional. -/
theorem passes_iff (w : Fin 4) (S : Finset PageId) : passes w S ↔ enough w S := by
  constructor
  · intro hp
    obtain ⟨h, hl⟩ := exists_light w
    exact enough_of_light_pass hl (hp h)
  · intro hs h
    by_cases hl : blockOf h = w
    · exact (light_passes hl hs).le
    · exact (heavy_passes hl hs.1).le

end KVReads.RefineKV.Switching

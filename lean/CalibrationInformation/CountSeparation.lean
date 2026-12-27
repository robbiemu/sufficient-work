module

public import CalibrationInformation.Table
public import Mathlib.Algebra.Order.BigOperators.Group.Finset
public import Mathlib.Data.Fintype.Card
import Mathlib.Tactic.Linarith

/-! Count separation on the public bank follows from the audited floor and within-source spread. -/

@[expose] public section

namespace CalibrationInformation

open Finset

variable {Tile : Type*}

def CountSeparated (d : Table Tile) : Prop :=
  ∀ s t : Finset Tile, s.card < t.card → d.second s < d.second t ∧ d.first t < d.first s

/-- Cancel the intersection of the two masks. At most 37 unmatched entries remain on
the smaller side when there are at most 76 tiles. -/
theorem sum_lt_of_public_bounds [Fintype Tile] [DecidableEq Tile] (hsize : Fintype.card Tile ≤ 76)
    (w : Tile → ℚ) (lo : ℚ) (hlo : 80192465 ≤ lo)
    (hw : ∀ i, lo ≤ w i ∧ w i ≤ lo + 1277318) (s t : Finset Tile) (h : s.card < t.card) :
    ∑ i ∈ s, w i < ∑ i ∈ t, w i := by
  have hdiff := card_sdiff_lt_card_sdiff_iff.mpr h
  have htot := card_sdiff_add_card s t
  have hunion := (s ∪ t).card_le_univ
  have hsub : (t \ s).card ≤ t.card := card_le_card sdiff_subset
  have hsmall : (s \ t).card ≤ 37 := by omega
  have hstep : (s \ t).card + 1 ≤ (t \ s).card := hdiff
  have hsmallQ : ((s \ t).card : ℚ) ≤ 37 := by exact_mod_cast hsmall
  have hstepQ : ((s \ t).card : ℚ) + 1 ≤ (t \ s).card := by exact_mod_cast hstep
  have hbudget : (s \ t).card • (lo + 1277318) < (t \ s).card • lo := by
    simp only [nsmul_eq_mul]
    calc
      _ < (((s \ t).card : ℚ) + 1) * lo := by nlinarith only [hlo, hsmallQ]
      _ ≤ _ := mul_le_mul_of_nonneg_right hstepQ (by linarith)
  have lower := sum_le_card_nsmul (s \ t) w _ fun i _ ↦ (hw i).2
  have upper := card_nsmul_le_sum (t \ s) w _ fun i _ ↦ (hw i).1
  rw [← sum_inter_add_sum_sdiff s t w, ← sum_inter_add_sum_sdiff t s w, inter_comm t s]
  exact add_lt_add_of_le_of_lt le_rfl (lower.trans_lt (hbudget.trans_le upper))

theorem countSeparated_of_public_bounds [Fintype Tile] [DecidableEq Tile]
    (hsize : Fintype.card Tile ≤ 76) (f b : ℚ) (gain price : Tile → ℚ)
    (glo plo : ℚ) (hglo : 80192465 ≤ glo) (hplo : 80192465 ≤ plo)
    (hg : ∀ i, glo ≤ gain i ∧ gain i ≤ glo + 1277318)
    (hp : ∀ i, plo ≤ price i ∧ price i ≤ plo + 1277318) :
    CountSeparated (Table.ofGainPrice f b gain price) := by
  intro s t h
  have hg' := sum_lt_of_public_bounds hsize gain glo hglo hg s t h
  have hp' := sum_lt_of_public_bounds hsize price plo hplo hp s t h
  simp only [Table.second, Table.first, Table.ofGainPrice_losses, ofLex_toLex]
  exact ⟨by linarith, by linarith⟩

end CalibrationInformation

module

public import KVReads.RefineKV.ReadBudget.Example.Pages
import Mathlib.Tactic

/-! Opening page A reverses the ranking of two closed pages in the exact row model. -/

@[expose] public section

namespace KVReads.RefineKV.Example

/-- Pages A and C have four rows of value zero. B has two rows of value 5/8.
Each page has half its logits at −log 2 and half at +log 2. -/
noncomputable def rankingPages (p : Fin 3) : Page ℝ :=
  if p = 1 then symmetric 1 (by decide) (5 / 8) else symmetric 2 (by decide) 0

noncomputable def rankingTable : PageTable (Fin 3) := tableOfPages rankingPages suffix.exactMass 1

private theorem ranking_coefficients (p : Fin 3) :
    rankingTable.approxMass p = (if p = 1 then 2 else 4) ∧
      rankingTable.exactMass p = (if p = 1 then 5 / 2 else 5) ∧
      rankingTable.margin p = (if p = 1 then 1 / 2 else 1) ∧
      rankingTable.distortion p = (if p = 1 then 5 / 12 else 0) := by
  by_cases hp : p = 1
  · obtain ⟨ha, hz, hm, hd⟩ := symmetric_coefficients 1 (by decide) (5 / 8)
    norm_num [rankingTable, tableOfPages, rankingPages, hp, ha, hz, hm, hd]
  · obtain ⟨ha, hz, hm, hd⟩ := symmetric_coefficients 2 (by decide) 0
    norm_num [rankingTable, tableOfPages, rankingPages, hp, ha, hz, hm, hd]

private theorem ranking_states :
    rankingTable.totals ∅ = ⟨11, 5 / 2, 5 / 12⟩ ∧
      rankingTable.totals {0} = ⟨12, 3 / 2, 5 / 12⟩ := by
  have hs : rankingTable.suffixMass = 1 := suffix_mass_value.1
  have before : rankingTable.totals ∅ = ⟨11, 5 / 2, 5 / 12⟩ := by
    norm_num [PageTable.totals, PageTable.initialMass, hs, Fin.sum_univ_three,
      fun p => (ranking_coefficients p).1, fun p => (ranking_coefficients p).2.2.1,
      fun p => (ranking_coefficients p).2.2.2]
  refine ⟨before, ?_⟩
  rw [show ({0} : Finset (Fin 3)) = insert 0 ∅ from rfl,
    PageTable.totals_insert _ _ (by simp), before, (ranking_coefficients 0).1,
    (ranking_coefficients 0).2.1, (ranking_coefficients 0).2.2.1, (ranking_coefficients 0).2.2.2]
  norm_num [Totals.update, Totals.updateWith]

noncomputable def rankingScore (opened : Finset (Fin 3)) (p : Fin 3) : ℝ :=
  (rankingTable.totals opened).rankScore (rankingTable.margin p) (rankingTable.distortion p)

/-- B's score crosses C's on opening A. -/
theorem ranking_scores :
    (rankingScore ∅ 1 = 89 / 88 ∧ rankingScore ∅ 2 = 1) ∧
      (rankingScore {0} 1 = 31 / 32 ∧ rankingScore {0} 2 = 1) := by
  norm_num [rankingScore, ranking_states.1, ranking_states.2, Totals.rankScore,
    fun p => (ranking_coefficients p).2.2.1, fun p => (ranking_coefficients p).2.2.2]

/-- The normalized page risks themselves switch strict order between the two states. -/
theorem row_ranking_reversal :
    let risk (opened : Finset (Fin 3)) (p : Fin 3) :=
      (rankingTable.totals opened).pageRisk (rankingTable.margin p) (rankingTable.distortion p)
    risk ∅ 2 < risk ∅ 1 ∧ risk {0} 1 < risk {0} 2 := by
  dsimp only
  norm_num [ranking_states.1, ranking_states.2, Totals.pageRisk,
    fun p => (ranking_coefficients p).2.2.1, fun p => (ranking_coefficients p).2.2.2]

end KVReads.RefineKV.Example

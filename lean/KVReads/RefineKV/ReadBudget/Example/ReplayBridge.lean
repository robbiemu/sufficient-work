module

public import KVReads.RefineKV.ReadBudget.Example
public import KVReads.Replay.RefineKV
import Mathlib.Tactic

/-! Compare the executable rational replay with the bounds formed from original row logits. -/

@[expose] public section

namespace KVReads.RefineKV.Example

/-- The three floor values reported by the unequal-price replay equal their
real-arithmetic counterparts on the original two pages. -/
theorem replay_agrees :
    table.budgetFloor rowPrice 2 = (KVReads.Replay.RefineKV.unequalFloor : ℝ) ∧
      table.countFloor 1 = (KVReads.Replay.RefineKV.unequalCountFloor : ℝ) ∧
      table.budgetFloor (fun _ ↦ 1) 1 = (KVReads.Replay.RefineKV.unequalUnitFloor : ℝ) := by
  obtain ⟨hrow, hcount, hunit, _⟩ := KVReads.Replay.RefineKV.unequalPriceCertificates
  have hunitReal : table.budgetFloor (fun _ ↦ 1) 1 = 0 := by
    simpa only [Nat.cast_one] using (table.budgetFloor_unitPrice 1).trans one_page_floor
  rw [two_row_floor, one_page_floor, hunitReal, hrow, hcount, hunit]
  norm_num

/-- Casting the rational ranking pass to the reals gives the scores computed from
the logits and values on B and C, with the same open set in each state. -/
theorem ranking_replay_agrees :
    let (before, after) := KVReads.Replay.RefineKV.rowRankScores
    before.map (fun q => (q : ℝ)) = [rankingScore ∅ 1, rankingScore ∅ 2] ∧
      after.map (fun q => (q : ℝ)) = [rankingScore {0} 1, rankingScore {0} 2] := by
  rw [KVReads.Replay.RefineKV.rowRankScores_exact]
  obtain ⟨⟨hb, hc⟩, ⟨hb', hc'⟩⟩ := ranking_scores
  norm_num [hb, hc, hb', hc']

end KVReads.RefineKV.Example

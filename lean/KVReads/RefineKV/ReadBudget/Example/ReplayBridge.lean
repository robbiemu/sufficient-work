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

end KVReads.RefineKV.Example

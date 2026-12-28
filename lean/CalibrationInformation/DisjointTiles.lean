module

public import Mathlib.Algebra.BigOperators.Group.Finset.Piecewise
public import Mathlib.Algebra.BigOperators.Group.Finset.Sigma
public import Mathlib.Algebra.Order.Field.Rat
public import Mathlib.Data.Fintype.Basic

/-! An output entry belongs to one tile. Its squared residual depends only on that tile's switch. -/

@[expose] public section

namespace CalibrationInformation

open Finset

variable {Tile Entry : Type*} [Fintype Tile] [DecidableEq Tile] [Fintype Entry]

/-- The entry index can include both an output row and a batch column. -/
def squaredLoss (owner : Entry → Tile) (residual : Bool → Entry → ℚ) (s : Finset Tile) : ℚ :=
  ∑ e, (residual (decide (owner e ∈ s)) e) ^ 2

/-- Loss on a single tile at one of its two settings. -/
def tileLoss (owner : Entry → Tile) (residual : Bool → Entry → ℚ) (b : Bool) (i : Tile) : ℚ :=
  ∑ e ∈ univ.filter (fun e ↦ owner e = i), (residual b e) ^ 2

theorem squaredLoss_eq_tiles (owner : Entry → Tile) (residual : Bool → Entry → ℚ)
    (s : Finset Tile) :
    squaredLoss owner residual s =
      ∑ i, if i ∈ s then tileLoss owner residual true i else tileLoss owner residual false i := by
  unfold squaredLoss
  rw [← sum_fiberwise univ owner]
  apply sum_congr rfl
  intro i _
  by_cases hi : i ∈ s <;> simp only [hi, ite_true, ite_false] <;>
    apply sum_congr rfl <;> intro e he <;> simp [(mem_filter.mp he).2, hi]

theorem tile_sum_eq_baseline_add (off on : Tile → ℚ) (s : Finset Tile) :
    (∑ i, if i ∈ s then on i else off i) =
      (∑ i, off i) + ∑ i ∈ s, (on i - off i) := by
  calc
    _ = ∑ i, (off i + (if i ∈ s then on i - off i else 0)) := by
      apply sum_congr rfl
      intro i _
      by_cases hi : i ∈ s <;> simp [hi]
    _ = _ := by rw [sum_add_distrib, sum_ite_mem, univ_inter]

/-- Direct construction of the baseline and the signed tile differences. -/
theorem squaredLoss_eq_tile_differences (owner : Entry → Tile) (residual : Bool → Entry → ℚ)
    (s : Finset Tile) :
    squaredLoss owner residual s = (∑ i, tileLoss owner residual false i) +
      ∑ i ∈ s, (tileLoss owner residual true i - tileLoss owner residual false i) := by
  rw [squaredLoss_eq_tiles, tile_sum_eq_baseline_add]

/-- The same data can be recovered from the all-off and single-switch mask queries. -/
theorem squaredLoss_eq_single_switches (owner : Entry → Tile) (residual : Bool → Entry → ℚ)
    (s : Finset Tile) :
    squaredLoss owner residual s = squaredLoss owner residual ∅ +
      ∑ i ∈ s, (squaredLoss owner residual {i} - squaredLoss owner residual ∅) := by
  simp [squaredLoss_eq_tile_differences]

end CalibrationInformation

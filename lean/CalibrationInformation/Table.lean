module

public import CalibrationInformation.DisjointTiles
public import Mathlib.Algebra.Order.Monoid.Prod

/-! Store second loss first in a lexicographic pair. Among masks of one size this
order chooses the least second budget, then the lowest first loss attainable there. -/

@[expose] public section

namespace CalibrationInformation

abbrev LossPair := ℚ ×ₗ ℚ

@[ext] structure Table (Tile : Type*) where
  base : LossPair
  change : Tile → LossPair

namespace Table

open Finset

variable {Tile : Type*}

def losses (d : Table Tile) (s : Finset Tile) : LossPair := d.base + ∑ i ∈ s, d.change i
def second (d : Table Tile) (s : Finset Tile) : ℚ := (ofLex (d.losses s)).1
def first (d : Table Tile) (s : Finset Tile) : ℚ := (ofLex (d.losses s)).2

theorem losses_le_iff (d e : Table Tile) (s t : Finset Tile) :
    d.losses s ≤ e.losses t ↔
      d.second s < e.second t ∨ d.second s = e.second t ∧ d.first s ≤ e.first t :=
  Prod.Lex.le_iff

theorem losses_ext {d e : Table Tile} {s t : Finset Tile} (hb : d.second s = e.second t)
    (hf : d.first s = e.first t) : d.losses s = e.losses t :=
  ofLex.injective (Prod.ext hb hf)

theorem losses_erase_add [DecidableEq Tile] (d : Table Tile) {s : Finset Tile} {i : Tile}
    (hi : i ∈ s) : d.losses (s.erase i) + d.change i = d.losses s := by
  rw [losses, losses, add_assoc, sum_erase_add _ _ hi]

/-- The signs are explicit: positive first gains decrease loss, positive second prices increase it. -/
def ofGainPrice (firstBase secondBase : ℚ) (gain price : Tile → ℚ) : Table Tile :=
  ⟨toLex (secondBase, firstBase), fun i ↦ toLex (price i, -gain i)⟩

theorem ofGainPrice_losses (firstBase secondBase : ℚ) (gain price : Tile → ℚ) (s : Finset Tile) :
    (ofGainPrice firstBase secondBase gain price).losses s =
      toLex (secondBase + ∑ i ∈ s, price i, firstBase - ∑ i ∈ s, gain i) := by
  have hsum : (∑ i ∈ s, toLex (price i, -gain i)) =
      toLex (∑ i ∈ s, price i, -(∑ i ∈ s, gain i)) := by
    induction s using Finset.cons_induction with
    | empty => simp only [sum_empty, neg_zero]; rfl
    | cons i s hi ih =>
      simp only [sum_cons, ih, ← toLex_add]
      simp [Prod.add_def, add_comm]
  unfold losses ofGainPrice
  rw [hsum, ← toLex_add]
  simp [Prod.add_def, sub_eq_add_neg]

/-- Construct both coordinates from disjoint squared residuals on the two fixed tasks. -/
def calibrated [Fintype Tile] [DecidableEq Tile] {Entry : Type*} [Fintype Entry]
    (owner : Entry → Tile) (r₁ r₂ : Bool → Entry → ℚ) : Table Tile :=
  let f := squaredLoss owner r₁
  let b := squaredLoss owner r₂
  ofGainPrice (f ∅) (b ∅) (fun i ↦ f ∅ - f {i}) (fun i ↦ b {i} - b ∅)

theorem calibrated_losses [Fintype Tile] [DecidableEq Tile] {Entry : Type*} [Fintype Entry]
    (owner : Entry → Tile) (r₁ r₂ : Bool → Entry → ℚ) (s : Finset Tile) :
    (calibrated owner r₁ r₂).losses s = toLex (squaredLoss owner r₂ s, squaredLoss owner r₁ s) := by
  rw [calibrated, ofGainPrice_losses, squaredLoss_eq_single_switches owner r₂ s,
    squaredLoss_eq_single_switches owner r₁ s]
  simp only [sub_eq_add_neg]
  rw [← Finset.sum_neg_distrib]
  simp [add_comm]

end Table

end CalibrationInformation

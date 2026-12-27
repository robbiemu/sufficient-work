module

public import CalibrationInformation.Payload.Fields
public import CalibrationInformation.Payload.Packet
public import Mathlib.Data.Fintype.BigOperators
public import Mathlib.Data.Fintype.Prod
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! The bit count applies to the same finite packet that answers a supplied mask. -/

@[expose] public section

namespace CalibrationInformation.Payload

open Finset

/-- The original target in 2⁻²⁶⁶ units and the decoded product in 2⁻⁴⁸ units. -/
def Cell.residual {k : ℕ} (d : Cell k) (useSeven : Bool) : ℚ :=
  d.target / (2 : ℚ) ^ 266 - ((if useSeven then d.q7 else d.q8 : ℤ) : ℚ) / (2 : ℚ) ^ 48

theorem Cell.residual_sq {k : ℕ} (d : Cell k) (b : Bool) :
    (d.residual b)^2 =
      (((d.base + 2^219 * (if b then d.change else 0) : ℤ) : ℚ) / 2^532) := by
  have h : (d.target - 2^218 * (if b then d.q7 else d.q8)) ^ 2 =
      d.base + 2^219 * (if b then d.change else 0) := by
    cases b
    · simp [Cell.base]
    · exact d.change_eq
  rw [← h, Int.cast_pow, Int.cast_sub, Int.cast_mul, Int.cast_pow, Int.cast_ofNat]
  rw [Cell.residual, show 532 = 266 * 2 by decide, pow_mul, ← div_pow, sub_div]
  congr 2
  rw [show 266 = 218 + 48 by decide, pow_add]
  exact (mul_div_mul_left _ _ (by positivity : (2 : ℚ) ^ 218 ≠ 0)).symm

variable {Entry Tile : Type*} [Fintype Entry] [Fintype Tile] [DecidableEq Tile]
    {k L P : ℕ}

/-- Restore a physical loss from the fixed-width packet. -/
def readLoss (p : Packet Tile L P) (s : Finset Tile) : ℚ :=
  (readTicks p s : ℚ) / 2^532

theorem Bank.selected_changes (b : Bank Entry Tile k L P) (s : Finset Tile) :
    (∑ e, if b.owner e ∈ s then (b.cells e).change else 0) = ∑ i ∈ s, b.delta i := by
  rw [← sum_fiberwise univ b.owner]
  calc
    _ = ∑ i, if i ∈ s then b.delta i else 0 := by
      apply sum_congr rfl
      intro i _
      by_cases hi : i ∈ s
      · rw [ite_eq_left hi, Bank.delta]
        apply sum_congr rfl
        intro e he
        rw [(mem_filter.mp he).2, ite_eq_left hi]
      · rw [ite_eq_right hi]
        apply sum_eq_zero
        intro e he
        rw [(mem_filter.mp he).2, ite_eq_right hi]
    _ = _ := by rw [sum_ite_mem, univ_inter]

/-- Theorem 1. This holds simultaneously for every supplied mask. -/
theorem Bank.exact_loss (b : Bank Entry Tile k L P) (s : Finset Tile) :
    readLoss b.encode s = squaredLoss b.owner (fun c e ↦ (b.cells e).residual c) s := by
  rw [readLoss, b.read_encode, ← b.selected_changes, Bank.baseline, mul_sum, ← sum_add_distrib,
    Int.cast_sum, div_eq_mul_inv, sum_mul, squaredLoss]
  apply sum_congr rfl
  intro e _
  rw [Cell.residual_sq, div_eq_mul_inv]
  simp

/-- Assemble the two channels directly from the field representations and public shape. -/
theorem all_mask_losses (owner : Entry → Tile) (left right : Entry → Fields k)
    (width : k ≤ 2 ^ L) (entries : Fintype.card Entry ≤ 2 ^ P)
    (tileSize : ∀ i, (univ.filter fun e ↦ owner e = i).card ≤ 2 ^ 11) :
    ∃ p : Packet Tile L P × Packet Tile L P, ∀ s : Finset Tile,
      (readLoss p.1 s, readLoss p.2 s) =
        (squaredLoss owner (fun c e ↦ (left e).cell.residual c) s,
         squaredLoss owner (fun c e ↦ (right e).cell.residual c) s) := by
  let bank (data : Entry → Fields k) : Bank Entry Tile k L P :=
    ⟨owner, fun e ↦ (data e).cell, width, entries, tileSize⟩
  exact ⟨((bank left).encode, (bank right).encode),
    fun s ↦ congrArg₂ Prod.mk ((bank left).exact_loss s) ((bank right).exact_loss s)⟩

/-- Logical payload width for two independent loss channels. -/
def bitCount (g L P : ℕ) := 2 * (1046 + P + 2 * L + g * (517 + 2 * L))

theorem packet_card (Tile : Type*) [Fintype Tile] [DecidableEq Tile] (L P : ℕ) :
    Fintype.card (Packet Tile L P × Packet Tile L P) =
      2 ^ bitCount (Fintype.card Tile) L P := by
  rw [Fintype.card_prod, Fintype.card_prod, Fintype.card_fun, Fintype.card_fin,
    Fintype.card_fin, ← pow_mul, ← pow_add, ← pow_add, baseBits, magBits, bitCount]
  congr 1
  ring

/-- The 4,864 by 896 expansion has 32 columns per task and 76 tiles. -/
theorem projection_shape :
    896 ≤ 2 ^ 10 ∧ 4864 * 32 ≤ 2 ^ 18 ∧ 64 * 32 = 2 ^ 11 ∧
    4864 = 76 * 64 ∧ bitCount 76 10 18 = 83792 := by decide

end CalibrationInformation.Payload

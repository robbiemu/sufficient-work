module

public import CalibrationInformation.Normal.Bank.Data

/-! The 584 shared coordinates have 43 patterns for the public weights and
A8 letters. Compression here is only for functions of those public fields.
The raw inputs on coordinates with the same pattern remain independent. -/

@[expose] public section

namespace CalibrationInformation.Normal

open Finset

abbrev Block := Fin 43

def blockOf (p : Common) : Block :=
  ⟨if p.val < 2 then p.val else if p.val < 10 ∨ 556 ≤ p.val then 2
   else if p.val < 32 then p.val-7 else if p.val < 540 then 25+p.val%2 else p.val-513,
   by split_ifs <;> omega⟩

def representative (b : Block) : Common :=
  ⟨if b.val < 3 then b.val else if b.val < 27 then b.val+7 else b.val+513,
   by split_ifs <;> omega⟩

def blockCount (b : Block) : ℕ :=
  if b.val = 2 then 36 else if b.val = 25 ∨ b.val = 26 then 254 else 1

set_option maxRecDepth 16000 in
set_option maxHeartbeats 2000000 in
theorem block_card : ∀ b, (univ.filter (fun p : Common ↦ blockOf p = b)).card = blockCount b := by
  decide +kernel

theorem sum_common_blocks (f : Common → ℤ) (hf : ∀ p, f p = f (representative (blockOf p))) :
    ∑ p, f p = ∑ b, (blockCount b : ℤ) * f (representative b) := by
  rw [← sum_fiberwise univ blockOf]
  apply sum_congr rfl
  intro b _
  calc
    _ = ∑ _p ∈ univ.filter (fun p : Common ↦ blockOf p = b), f (representative b) := by
      apply sum_congr rfl
      intro p hp
      rw [hf p, (mem_filter.mp hp).2]
    _ = _ := by simp [block_card]

set_option maxRecDepth 16000 in
set_option maxHeartbeats 2000000 in
theorem wCommon_block : ∀ r p, wCommon r p = wCommon r (representative (blockOf p)) := by
  decide +kernel

set_option maxRecDepth 16000 in
set_option maxHeartbeats 2000000 in
theorem aCode_block : ∀ t c p, aCode t c (commonAddr p) =
    aCode t c (commonAddr (representative (blockOf p))) := by decide +kernel

end CalibrationInformation.Normal

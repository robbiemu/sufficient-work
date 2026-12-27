module

public import CalibrationInformation.Normal.Bank.Layout

/-! Unperturbed public drives at the reference addresses. The two paired
columns use the BF16 source peak 238·2⁻¹², whose A8 reconstruction exceeds it
by one unit of 2⁻²². Every other nonzero drive is an exact scale multiple. -/

@[expose] public section

namespace CalibrationInformation.Normal

def driveValue (s : ScaleClass) (letter : ℤ) : ℤ :=
  if s = .paired ∧ letter = 127 then s.peak else s.scale*letter

def referenceBatch (t : Bool) (c : Col) (p : Addr) : ℤ :=
  driveValue (scaleClass c) (aCode t c p)

set_option maxRecDepth 16000 in
set_option maxHeartbeats 2000000 in
private theorem reference_blocks : ∀ t c b, let v := aCode t c (commonAddr (representative b))
    InCell (scaleClass c) v (driveValue (scaleClass c) v) := by decide +kernel

private theorem zero_drive (s : ScaleClass) : InCell s 0 (driveValue s 0) := by
  cases s <;> decide +kernel

theorem reference_consistent (t : Bool) : Consistent t (referenceBatch t) := by
  apply consistent_of_anchor
  · intro c p
    unfold referenceBatch
    obtain ⟨s,rfl⟩ := address.surjective p
    rcases s with p | (⟨i,f⟩ | p)
    · rw [address_common, aCode_block t c p]
      exact reference_blocks _ _ _
    · simpa only [address_field, aCode_private] using zero_drive (scaleClass c)
    · have hc : aCode t c (address (.inr (.inr p))) = 0 := by
        apply aCode_tail
        rw [address_pad]
        omega
      rw [hc]
      exact zero_drive _
  · intro c
    simp only [referenceBatch, aCode_anchor, aPeak]
    cases scaleClass c <;> decide +kernel

theorem reference_fields (t : Bool) (c : Col) :
    Necessary.encode 127 127 (fun p ↦ scalar (referenceBatch t c p)) = aFields t c :=
  (reference_consistent t).2 c

theorem weight_anchor_zero (i : Tile) (a : Position) : weight i a 1 = 0 := by
  have h : (1 : Addr) = commonAddr 1 := rfl
  simp [weight, h, prototype, wCommon_anchor]

theorem weight_padding_zero (i : Tile) (a : Position) (j : Fin 8) :
    weight i a (address (.inr (.inr j))) = 0 := by simp [weight, prototype]

theorem native_tile_index (r : Fin 4864) : (globalRow.symm r).1.val = r.val / 64 := rfl
theorem native_row_index (r : Fin 4864) : (globalRow.symm r).2.val = r.val % 64 := rfl

end CalibrationInformation.Normal

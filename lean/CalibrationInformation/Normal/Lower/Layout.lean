module

public import CalibrationInformation.Normal.Bank.Data
public import Mathlib.Data.Fintype.Sum

/-! Split the 584 common addresses into the blocks used by the source construction.
The remaining eight addresses beyond the four private fields of all 76 tiles are zero. -/

@[expose] public section

namespace CalibrationInformation.Normal.Lower

open Finset

abbrev Slot := Fin 2 ⊕ (Fin 36 ⊕ (Fin 18 ⊕ (Fin 512 ⊕ Fin 16)))

def biasPos (k : Fin 36) : ℕ := if k.val < 8 then 2+k.val else 548+k.val

def commonPos : Slot → Common
  | .inl k => ⟨k.val, by omega⟩
  | .inr (.inl k) => ⟨biasPos k, by unfold biasPos; split <;> omega⟩
  | .inr (.inr (.inl k)) => ⟨10+k.val, by omega⟩
  | .inr (.inr (.inr (.inl k))) => ⟨28+k.val, by omega⟩
  | .inr (.inr (.inr (.inr k))) => ⟨540+k.val, by omega⟩

def splitPos (j : Common) : Slot :=
  if h₀ : j.val < 2 then .inl ⟨j.val, h₀⟩
  else if h₁ : j.val < 10 then .inr (.inl ⟨j.val-2, by omega⟩)
  else if h₂ : j.val < 28 then .inr (.inr (.inl ⟨j.val-10, by omega⟩))
  else if h₃ : j.val < 540 then .inr (.inr (.inr (.inl ⟨j.val-28, by omega⟩)))
  else if h₄ : j.val < 556 then .inr (.inr (.inr (.inr ⟨j.val-540, by omega⟩)))
  else .inr (.inl ⟨j.val-548, by omega⟩)

def slotEquiv : Slot ≃ Common where
  toFun := commonPos
  invFun := splitPos
  left_inv := by decide +kernel
  right_inv := by decide +kernel

/-- The unreduced integers at one column of a source. -/
structure Column where
  origin : ℤ
  anchor : ℤ
  bias : Fin 36 → ℤ
  low : Fin 18 → ℤ
  drive : Fin 512 → ℤ
  extra : Fin 16 → ℤ
  localField : Tile → Field → ℤ

def Column.atSlot (u : Column) : Slot → ℤ
  | .inl j => if j = 0 then u.origin else u.anchor
  | .inr (.inl j) => u.bias j
  | .inr (.inr (.inl j)) => u.low j
  | .inr (.inr (.inr (.inl j))) => u.drive j
  | .inr (.inr (.inr (.inr j))) => u.extra j

def Column.raw (u : Column) (p : Addr) : ℤ :=
  if hc : p.val < 584 then u.atSlot (splitPos ⟨p.val,hc⟩)
  else if hp : p.val < 888 then u.localField
    ⟨(p.val-584)/4, by omega⟩ ⟨(p.val-584)%4, by omega⟩
  else 0

@[simp] theorem Column.raw_common (u : Column) (j : Common) :
    u.raw (commonAddr j) = u.atSlot (splitPos j) := by simp [Column.raw, commonAddr, j.isLt]

@[simp] theorem Column.raw_slot (u : Column) (s : Slot) :
    u.raw (commonAddr (commonPos s)) = u.atSlot s := by
  rw [Column.raw_common, show splitPos (commonPos s) = s from slotEquiv.left_inv _]

@[simp] theorem Column.raw_private (u : Column) (i : Tile) (f : Field) :
    u.raw (fieldAddr i f) = u.localField i f := by
  unfold Column.raw fieldAddr
  simp only [show ¬584+4*i.val+f.val < 584 by omega,
    show 584+4*i.val+f.val < 888 by omega, dite_true, dite_false]
  apply congrArg₂ u.localField <;> apply Fin.ext <;> dsimp <;> omega

def pack (u : Col → Column) : Batch := fun c ↦ (u c).raw

theorem common_sum (f : Common → ℤ) :
    (∑ j, f j) =
      f (commonPos (.inl 0)) + f (commonPos (.inl 1)) +
      ∑ k, f (commonPos (.inr (.inl k))) +
      (∑ k, f (commonPos (.inr (.inr (.inl k))))) +
      (∑ k, f (commonPos (.inr (.inr (.inr (.inl k)))))) +
      ∑ k, f (commonPos (.inr (.inr (.inr (.inr k))))) := by
  rw [← slotEquiv.sum_comp]
  simp only [Fintype.sum_sum_type, Fin.sum_univ_two, slotEquiv, Equiv.coe_fn_mk]
  abel

theorem originWeight (r : Row) : wCommonAt r 0 = wPeak r := by simp [wCommonAt]

theorem anchorWeight (r : Row) : wCommonAt r 1 = 0 := by
  unfold wCommonAt
  simp only [isBias]
  split_ifs <;> simp_all <;> omega

def regular (r : Row) : Bool := 11 ≤ r.val && r.val < 13

def driveWeight (r : Row) (k : Fin 512) : ℤ :=
  if regular r then 3932160 else if r.val = 13 then
    if k.val%2 = 0 then 4227072 else -4194304
  else 0

def biasWeight (r : Row) : ℤ := if regular r then 425984 else 0

def extraWeight (r : Row) (k : Fin 16) : ℤ :=
  if r.val = 13 then offsetWeight k.val else 0

theorem weight_drive (r : Row) (k : Fin 512) : wCommonAt r (28+k.val) = driveWeight r k := by
  unfold wCommonAt driveWeight regular
  split_ifs <;> simp_all <;> omega

theorem weight_bias (r : Row) (k : Fin 36) : wCommonAt r (biasPos k) = biasWeight r := by
  unfold wCommonAt biasPos biasWeight regular isBias
  split_ifs <;> simp_all <;> omega

theorem weight_extra (r : Row) (k : Fin 16) : wCommonAt r (540+k.val) = extraWeight r k := by
  unfold wCommonAt extraWeight isBias
  split_ifs <;> simp_all <;> omega

theorem target_pack (u : Col → Column) (i : Tile) (r : Row) (c : Col) :
    target (pack u) i r c =
      wPeak r * (u c).origin +
      biasWeight r * (∑ k, (u c).bias k) +
      (∑ k, wCommonAt r (10+k.val) * (u c).low k) +
      (∑ k, driveWeight r k * (u c).drive k) +
      (∑ k, extraWeight r k * (u c).extra k) +
      ∑ f, wPrivate r f * (u c).localField i f := by
  unfold target commonProduct privateProduct pack
  rw [common_sum]
  simp only [Column.raw_slot, Column.raw_private]
  norm_num [wCommon, commonPos, Column.atSlot, originWeight, anchorWeight,
    weight_bias, weight_drive, weight_extra, ← mul_sum]

end CalibrationInformation.Normal.Lower

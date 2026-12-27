module

public import CalibrationInformation.Normal.Upper.Counting.Cube
import Mathlib.Data.Finset.Sort
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Adding the position turns a sorted word into a strictly increasing one.
The inverse subtracts the position from the canonical ordering of a subset. -/

@[expose] public section

noncomputable section

namespace CalibrationInformation.Normal.Upper.Counting

open Finset

variable {n : ℕ}

def spread (w : Word n) (i : Tile) : Fin (n+76) :=
  ⟨(w i).val + i.val, by have := (w i).isLt; omega⟩

theorem spread_strict {w : Word n} (hw : w ∈ wordSet true false n) : StrictMono (spread w) := by
  intro i j hij
  exact Nat.add_lt_add_of_le_of_lt (full_mem.mp hw rfl hij.le) hij

theorem spread_card {w : Word n} (hw : w ∈ wordSet true false n) :
    (univ.image (spread w)).card = 76 := by
  rw [card_image_of_injective _ (spread_strict hw).injective,card_univ,Fintype.card_fin]

theorem spread_inj {v w : Word n} (hv : v ∈ wordSet true false n)
    (hw : w ∈ wordSet true false n) (h : univ.image (spread v) = univ.image (spread w)) :
    v = w := by
  have eq : spread v = spread w := by
    have h₁ := orderEmbOfFin_unique (spread_card hw)
      (fun i ↦ h ▸ mem_image_of_mem (spread v) (mem_univ i)) (spread_strict hv)
    have h₂ := orderEmbOfFin_unique (spread_card hw)
      (fun i ↦ mem_image_of_mem (spread w) (mem_univ i)) (spread_strict hw)
    exact h₁.trans h₂.symm
  funext i
  exact Fin.ext (Nat.add_right_cancel (congrArg Fin.val (congrFun eq i)))

def gaps (v : Tile ↪o Fin (n+76)) (i : Tile) := (v i).val - i.val

theorem spaced (v : Tile ↪o Fin (n+76)) {i j : Tile} (hij : i ≤ j) :
    (v i).val + j.val ≤ (v j).val + i.val := by
  obtain ⟨j,hj⟩ := j
  change i.val ≤ j at hij
  induction j, hij using Nat.le_induction with
  | base => exact le_rfl
  | succ k _ ih =>
    have hk : k < 76 := by omega
    have h := ih hk
    have hv : (v ⟨k,hk⟩).val < (v ⟨k+1,hj⟩).val := v.strictMono (by exact Nat.lt_succ_self k)
    change (v i).val + k ≤ (v ⟨k,hk⟩).val + i.val at h
    change (v i).val + (k+1) ≤ (v ⟨k+1,hj⟩).val + i.val
    omega

theorem position_le (v : Tile ↪o Fin (n+76)) (i : Tile) : i.val ≤ (v i).val := by
  have h := spaced v (Fin.zero_le i)
  rw [Fin.val_zero] at h
  omega

def closeGaps (v : Tile ↪o Fin (n+76)) : Word n :=
  fun i ↦ ⟨gaps v i, by
    have hi : i ≤ (75 : Tile) := by exact Nat.le_of_lt_succ i.isLt
    have h := spaced v hi
    have hv := (v 75).isLt
    change (v i).val + 75 ≤ (v 75).val + i.val at h
    unfold gaps
    omega⟩

theorem closeGaps_mem (v : Tile ↪o Fin (n+76)) : closeGaps v ∈ wordSet true false n := by
  refine full_mem.mpr fun _ i j hij ↦ ?_
  change (v i).val - i.val ≤ (v j).val - j.val
  have := spaced v hij
  omega

theorem spread_closeGaps (v : Tile ↪o Fin (n+76)) : spread (closeGaps v) = v := by
  funext i
  exact Fin.ext (Nat.sub_add_cancel (position_le v i))

theorem ordered_count (n : ℕ) : (wordSet true false n).card = (n+76).choose 76 := by
  let all := (univ : Finset (Fin (n+76)))
  have h : (wordSet true false n).card = (all.powersetCard 76).card := by
    refine card_bij (fun w _ ↦ univ.image (spread w)) ?_
      (fun _ hv _ hw ↦ spread_inj hv hw) ?_
    · exact fun w hw ↦ mem_powersetCard.mpr ⟨subset_univ _,spread_card hw⟩
    · intro s hs
      have he := (mem_powersetCard.mp hs).2
      refine ⟨closeGaps (s.orderEmbOfFin he), closeGaps_mem _, ?_⟩
      rw [spread_closeGaps,image_orderEmbOfFin_univ]
  rw [h,card_powersetCard,show all.card = n+76 from by simp [all]]

end CalibrationInformation.Normal.Upper.Counting

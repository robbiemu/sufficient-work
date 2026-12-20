module

public import WalshSigns.Scan.Outer.Interface
public import Mathlib.Data.Fin.Embedding
public import Mathlib.Data.Nat.Log
public import Mathlib.Logic.Equiv.Bool
public import Mathlib.Logic.Equiv.Fin.Basic

/-! Finite indices for the scan algorithm. The first Boolean of a slot is its
least significant bit. In both enumerations true comes before false. -/

@[expose] public section

namespace WalshSigns.Scan.Padding

open CappedEnergy (Slots)
open Outer (Label)

def height (d : ℕ) := Nat.clog 2 d

theorem width_ge (d : ℕ) : d ≤ 2 ^ height d := Nat.le_pow_clog (by decide) d

theorem width_le {d : ℕ} (hd : 0 < d) : 2 ^ height d ≤ 2 * d := by
  cases he : height d with
  | zero => simp; omega
  | succ n =>
    have h : 2 ^ n < d := Nat.pow_lt_of_lt_clog (b := 2)
      (show n < height d by rw [he]; omega)
    rw [pow_succ, Nat.mul_comm]
    exact Nat.mul_le_mul_left 2 h.le

def bitEquiv : Bool ≃ Fin 2 := Equiv.boolNot.trans finTwoEquiv.symm

def slotsEquiv : (n : ℕ) → Slots n ≃ Fin (2 ^ n)
  | 0 => finOneEquiv.symm
  | n + 1 =>
    (Equiv.prodComm Bool (Slots n)).trans <|
      (Equiv.prodCongr (slotsEquiv n) bitEquiv).trans <|
        finProdFinEquiv.trans (finCongr (pow_succ 2 n).symm)

def labelEquiv (m : ℕ) : Label m ≃ Fin (2 * m) :=
  (Equiv.prodCongr (Equiv.refl (Fin m)) bitEquiv).trans <|
    finProdFinEquiv.trans (finCongr (Nat.mul_comm m 2))

theorem slots_succ {n : ℕ} (b : Bool) (k : Slots n) :
    (slotsEquiv (n + 1) (b, k)).val = (if b then 0 else 1) + 2 * (slotsEquiv n k).val := by
  cases b <;> rfl

theorem label_val {m : ℕ} (j : Fin m) (b : Bool) :
    (labelEquiv m (j, b)).val = (if b then 0 else 1) + 2 * j.val := by
  cases b <;> rfl

def index (d : ℕ) : Fin d ↪ Slots (height d) :=
  (Fin.castLEEmb (width_ge d)).trans (slotsEquiv (height d)).symm.toEmbedding

variable {α : Type} {d : ℕ}

theorem slots_index (j : Fin d) :
    slotsEquiv (height d) (index d j) = Fin.castLE (width_ge d) j :=
  (slotsEquiv (height d)).apply_symm_apply _

def pad [Zero α] (x : Fin d → α) (k : Slots (height d)) : α :=
  let u := (slotsEquiv (height d) k).val
  if h : u < d then x ⟨u, h⟩ else 0

def unpad (d : ℕ) (s : Slots (height d) → α) (j : Fin d) : α := s (index d j)

@[simp] theorem pad_index [Zero α] (x : Fin d → α) (j : Fin d) :
    pad x (index d j) = x j := by
  simp [pad, slots_index]

@[simp] theorem unpad_pad [Zero α] (x : Fin d → α) : unpad d (pad x) = x := by
  funext j
  exact pad_index x j

theorem pad_zero [Zero α] (x : Fin d → α) (k : Slots (height d))
    (hk : k ∉ Set.range (index d)) : pad x k = 0 := by
  simp only [pad]
  split
  next h =>
    exfalso
    refine hk ⟨⟨_, h⟩, (slotsEquiv (height d)).injective ?_⟩
    rw [slots_index]
    rfl
  next => rfl

end WalshSigns.Scan.Padding

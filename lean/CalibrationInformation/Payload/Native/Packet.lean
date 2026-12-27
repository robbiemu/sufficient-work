module

public import CalibrationInformation.Payload.Native.Residual
public import CalibrationInformation.Table
public import Mathlib.Data.Nat.Log
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Consecutive tiles, including a possibly short last tile, with two batches
of 32 columns. The only source-dependent fields in the packet are the
unsigned loss and the signed change words for each task. -/

@[expose] public section

noncomputable section

namespace CalibrationInformation.Payload.Native

open Finset

open Necessary

def groups (m : ℕ) := (m+63)/64
abbrev Tile (m : ℕ) := Fin (groups m)
abbrev Entry (m : ℕ) := Fin m × Fin 32
abbrev Mask (m : ℕ) := Finset (Tile m)
abbrev Channel (m k : ℕ) := Packet (Tile m) (Nat.clog 2 k) (Nat.clog 2 (32*m))
abbrev Message (m k : ℕ) := Channel m k × Channel m k

structure Source (m k : ℕ) where
  weight : Fin m → Row k
  input : Bool → Fin 32 → Row k

variable {m k : ℕ}

def owner (e : Entry m) : Tile m :=
  ⟨e.1.val/64, by unfold groups; omega⟩

private theorem card_of_slot {α β : Type} [Fintype β] (f : α → β) {s : Finset α}
    (inj : (s : Set α).InjOn f) : s.card ≤ Fintype.card β := by
  rw [← card_univ]
  exact card_le_card_of_injOn f (fun _ _ ↦ mem_univ _) inj

theorem tile_count (i : Tile m) : (univ.filter fun e : Entry m ↦ owner e = i).card ≤ 2^11 := by
  let slot (e : Entry m) : Fin 64 × Fin 32 := (⟨e.1.val%64,by omega⟩,e.2)
  have h : Fintype.card (Fin 64 × Fin 32) = 2^11 := by
    rw [Fintype.card_prod,Fintype.card_fin,Fintype.card_fin]
    decide
  rw [← h]
  refine card_of_slot slot ?_
  intro x hx y hy eq
  have hi := (mem_filter.mp hx).2.trans (mem_filter.mp hy).2.symm
  have hq : x.1.val / 64 = y.1.val / 64 := congrArg Fin.val hi
  have hr : x.1.val % 64 = y.1.val % 64 := congrArg (fun z ↦ z.1.val) eq
  exact Prod.ext (Fin.ext (by omega)) (congrArg (fun z : Fin 64 × Fin 32 ↦ z.2) eq)

def bank (z : Source m k) (t : Bool) :
    Payload.Bank (Entry m) (Tile m) k (Nat.clog 2 k) (Nat.clog 2 (32*m)) where
  owner := owner
  cells e := cell (z.weight e.1) (z.input t e.2)
  width := Nat.le_pow_clog (by decide) _
  entries := by
    rw [Fintype.card_prod,Fintype.card_fin,Fintype.card_fin,Nat.mul_comm m]
    exact Nat.le_pow_clog (by decide) _
  tileSize := tile_count

def setup (z : Source m k) : Message m k := ((bank z false).encode,(bank z true).encode)

def read (p : Message m k) (s : Mask m) : LossPair :=
  toLex (readLoss p.2 s,readLoss p.1 s)

def errors (z : Source m k) (t b : Bool) (e : Entry m) : ℚ :=
  residual (z.weight e.1) (z.input t e.2) b

def direct (z : Source m k) (s : Mask m) : LossPair :=
  toLex (squaredLoss owner (errors z true) s,squaredLoss owner (errors z false) s)

theorem channel_loss (z : Source m k) (t : Bool) (s : Mask m) :
    readLoss (bank z t).encode s = squaredLoss owner (errors z t) s := by
  rw [Payload.Bank.exact_loss]
  simp only [bank,cell_residual]
  rfl

theorem read_setup (z : Source m k) : read (setup z) = direct z := by
  funext s
  simp only [read,setup,channel_loss,direct]

def bits (m k : ℕ) := bitCount (groups m) (Nat.clog 2 k) (Nat.clog 2 (32*m))

theorem size (m k : ℕ) : Fintype.card (Message m k) = 2^bits m k := by
  rw [packet_card,Fintype.card_fin]
  rfl

theorem shape : bits 4864 896 = 83792 := by decide +kernel

end CalibrationInformation.Payload.Native

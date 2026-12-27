module

public import CalibrationInformation.Payload.Cell
public import CalibrationInformation.DisjointTiles
public import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! A packet stores an unsigned baseline and one biased signed word per tile.
The public dimensions satisfy k ≤ 2^L and the number of output entries is at most 2^P. -/

@[expose] public section

namespace CalibrationInformation.Payload

open Finset

/-- Store a signed change by adding one half of the code range. -/
def encodeDelta {w : ℕ} (z : ℤ) (h : Fits w z) : Fin (2 ^ (w + 1)) := by
  have hz := abs_lt.mp h
  have hn : 0 ≤ z + 2 ^ w := by omega
  refine ⟨(z + 2 ^ w).toNat, (Int.toNat_lt hn).mpr ?_⟩
  rw [Nat.cast_pow, Nat.cast_ofNat, pow_succ, mul_two]
  exact add_lt_add_left hz.2 _

def decodeDelta (w : ℕ) (u : Fin (2 ^ (w + 1))) : ℤ := (u.val : ℤ) - 2 ^ w

theorem decode_encode {w : ℕ} (z : ℤ) (h : Fits w z) :
    decodeDelta w (encodeDelta z h) = z := by
  have hz := abs_lt.mp h
  have hn : 0 ≤ z + 2 ^ w := by omega
  simp [decodeDelta, encodeDelta, Int.toNat_of_nonneg hn]

/-- All sampled entries for one task with an assignment to disjoint tiles. -/
structure Bank (Entry Tile : Type*) [Fintype Entry] [DecidableEq Tile] (k L P : ℕ) where
  owner : Entry → Tile
  cells : Entry → Cell k
  width : k ≤ 2 ^ L
  entries : Fintype.card Entry ≤ 2 ^ P
  tileSize : ∀ i, (univ.filter fun e ↦ owner e = i).card ≤ 2 ^ 11

def baseBits (L P : ℕ) := 1046 + P + 2 * L
def magBits (L : ℕ) := 516 + 2 * L

/-- The packet type has no source fields other than the indicated finite words. -/
abbrev Packet (Tile : Type*) (L P : ℕ) :=
  Fin (2 ^ baseBits L P) × (Tile → Fin (2 ^ (magBits L + 1)))

namespace Bank

variable {Entry Tile : Type*} [Fintype Entry] [DecidableEq Tile] {k L P : ℕ}
    (b : Bank Entry Tile k L P)

def baseline : ℤ := ∑ e, (b.cells e).base

def delta (i : Tile) : ℤ := ∑ e ∈ univ.filter (fun e ↦ b.owner e = i), (b.cells e).change

theorem baseline_nonneg : 0 ≤ b.baseline :=
  sum_nonneg fun _ _ ↦ sq_nonneg _

theorem baseline_fits : Fits (baseBits L P) b.baseline := by
  rw [baseBits, show 1046 + P + 2 * L = P + (1046 + 2 * L) by omega]
  exact Fits.total _ (by rw [card_univ]; exact b.entries)
    fun e _ ↦ (b.cells e).base_fits b.width

theorem delta_fits (i : Tile) : Fits (magBits L) (b.delta i) := by
  rw [magBits, show 516 + 2 * L = 11 + (505 + 2 * L) by omega]
  exact Fits.total _ (b.tileSize i) fun e _ ↦ (b.cells e).change_fits b.width

def encode : Packet Tile L P :=
  (⟨b.baseline.toNat, (Int.toNat_lt b.baseline_nonneg).mpr (by
    rw [Nat.cast_pow, Nat.cast_ofNat]
    exact (abs_lt.mp b.baseline_fits).2)⟩,
    fun i ↦ encodeDelta (b.delta i) (b.delta_fits i))

end Bank

/-- Read in units of 2⁻⁵³² using just the packet, public parameters and selected mask. -/
def readTicks {Tile : Type*} {L P : ℕ} (p : Packet Tile L P) (s : Finset Tile) : ℤ :=
  (p.1.val : ℤ) + 2 ^ 219 * ∑ i ∈ s, decodeDelta (magBits L) (p.2 i)

namespace Bank

variable {Entry Tile : Type*} [Fintype Entry] [DecidableEq Tile]
    {k L P : ℕ} (b : Bank Entry Tile k L P)

theorem read_encode (s : Finset Tile) :
    readTicks b.encode s = b.baseline + 2 ^ 219 * ∑ i ∈ s, b.delta i := by
  simp only [readTicks, encode, Int.toNat_of_nonneg b.baseline_nonneg, decode_encode]

end Bank

end CalibrationInformation.Payload

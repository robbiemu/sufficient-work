module

public import WalshSigns.Scan.Access.Correct
import Mathlib.Tactic.GCongr
import Mathlib.Tactic.Ring

/-! # A single full scan

Charge the matrix load even when the bank has just one vector. Store
the two padded matrix channels once. Later calls read these ordinary
arrays. Their operation counts include those reads.
-/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan

open Outer (Table)
open CappedEnergy (IsSign)
open Evaluate (span)
open Padding (height)
open Packing (encodeWork)
open Setup (cap)

variable {m d : ℕ} (hm : 0 < m) (hd : 0 < d)

/-- Read the table and compare every entry to zero, initialize both
channels, and write padded data. Include index and loop overhead. -/
def tableLoad (d : ℕ) := 32 * (d * 2^height d + 1)

def fromTable (M : Table d) : Access m d :=
  if h : 2*m ≤ d then
    ⟨2*m, (Nat.le_add_right _ _).trans (Setup.fits hm hd), tableLoad d,
      Evaluate.packBank (cap hm hd) M⟩
  else
    ⟨d, le_trans (by omega) (Setup.fits hm hd), tableLoad d,
      Evaluate.packMatrix (cap hm hd) (Evaluate.table M)⟩

theorem table_rows (M : Table d) : (fromTable hm hd M).rows = min (2*m) d := by
  unfold fromTable
  split
  · exact (min_eq_left ‹_›).symm
  · exact (min_eq_right (by omega : d ≤ 2*m)).symm

include hm hd

theorem table_scale : tableLoad d ≤ 256 * (d^2 + m*d) := by
  have hw := Padding.width_le hd
  unfold tableLoad
  have hb := Nat.mul_le_mul_left d hw
  rw [show d * (2*d) = 2*d^2 by ring] at hb
  have := Nat.mul_pos hm hd
  omega

private theorem table_area {a b : ℕ} (choice : (a = d ∧ b = 2*m) ∨ (a = 2*m ∧ b = d)) :
    span d a b (encodeWork a (2^height d)) ≤ 512 * (d^2 + m*d) := by
  have hw := Padding.width_le hd
  have hm' := Nat.le_mul_of_pos_right m hd
  have hd' := Nat.le_mul_of_pos_left d hm
  have := Nat.mul_pos hm hd
  refine le_trans (b := Packing.area a b (2*d) (2*d) (encodeWork a (2*d))) ?_ ?_
  · unfold span Packing.area encodeWork
    gcongr
  · unfold Packing.area encodeWork
    rcases choice with ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩ <;> ring_nf at * <;> omega

theorem table_valid {A : Table d} (hA : ∀ k j, IsSign (A k j)) (b : Bool) :
    Access.Valid hm hd (fromTable hm hd (supplied A b)) A (d^2 + m*d) := by
  refine ⟨Nat.le_add_left .., by rw [table_rows]; exact min_le_right .., ?_, ?_⟩
  · unfold fromTable
    split <;> exact table_scale hm hd
  · unfold fromTable
    split
    · have hf : 2*m ≤ 2 ^ Setup.inputBits m d :=
        (Nat.le_add_right _ _).trans (Setup.fits hm hd)
      exact ⟨_, table_area hm hd (.inr ⟨rfl,rfl⟩),
        Evaluate.bank_spec hm hd hA b _ (Evaluate.primes hf)⟩
    · have hf : d ≤ 2 ^ Setup.inputBits m d := le_trans (by omega) (Setup.fits hm hd)
      exact ⟨_, table_area hm hd (.inl ⟨rfl,rfl⟩),
        Evaluate.matrix_spec hm hd hA b _ (Evaluate.primes hf) (Evaluate.table_spec _)⟩

end WalshSigns.Scan

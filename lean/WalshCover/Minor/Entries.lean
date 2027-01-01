module

public import Mathlib.Basic.Real.Basic
public import Mathlib.Data.Nat.BitIndices
public import Mathlib.Data.ZMod.Basic
public import Mathlib.LinearAlgebra.Matrix.Defs
import Mathlib.Algebra.BigOperators.Ring.Finset

/-!
# Leading Walsh minors

Using sets of one-bits makes the entries independent of any ambient word length.
For a column below `2 ^ a`, its entry in every row uses only the low `a` bits.
-/

@[expose] public section

namespace WalshCover

/-- Positions of the ones in the binary expansion, starting at position zero. -/
def oneBits (x : ℕ) : Finset ℕ := x.bitIndices.toFinset

/-- The leading `n` rows and columns in binary order. -/
noncomputable def minor (n : ℕ) : Matrix (Fin n) (Fin n) ℝ :=
  Matrix.of fun y x => (-1) ^ (oneBits x.val ∩ oneBits y.val).card

/-- The digit at position `i` as an element of the binary field. -/
def bit (x i : ℕ) : ZMod 2 := if x.testBit i then 1 else 0

private theorem dot_eq_card {x y a : ℕ} (hx : x < 2 ^ a) :
    (∑ i : Fin a, bit x i.val * bit y i.val) = ((oneBits x ∩ oneBits y).card : ZMod 2) := by
  have hinter : oneBits x ∩ oneBits y =
      (Finset.range a).filter fun i => x.testBit i ∧ y.testBit i := by
    ext i
    simp only [oneBits, Finset.mem_inter, List.mem_toFinset, Nat.mem_bitIndices,
      Finset.mem_filter, Finset.mem_range]
    refine ⟨fun h => ⟨?_, h⟩, And.right⟩
    exact (Nat.pow_lt_pow_iff_right (by decide : 1 < 2)).mp
      ((Nat.ge_two_pow_of_testBit h.1).trans_lt hx)
  rw [Fin.sum_univ_eq_sum_range (fun i => bit x i * bit y i), hinter, ← Finset.sum_boole]
  exact Finset.sum_congr rfl fun _ _ => by simp only [bit, ite_mul, one_mul, zero_mul, ite_and]

/-- The binary dot product needs a width bound only on the column. -/
theorem minor_apply_low {n a : ℕ} (y x : Fin n) (hx : x.val < 2 ^ a) :
    minor n y x = (-1 : ℝ) ^ (∑ i : Fin a, bit x.val i.val * bit y.val i.val).val := by
  rw [minor, Matrix.of_apply, dot_eq_card hx, ZMod.val_natCast, ← neg_one_pow_eq_pow_mod_two]

end WalshCover

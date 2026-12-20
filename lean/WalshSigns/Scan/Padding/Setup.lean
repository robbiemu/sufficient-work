module

public import WalshSigns.Scan.Padding.Tables
public import WalshSigns.Scan.Setup.Double
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Ring

/-! Compute the height by doubling and build the inverse address tables once.
A slot at depth i takes i Boolean tests, doublings and additions to address.
The two children of a slot require no division to generate. -/

@[expose] public section

namespace WalshSigns.Scan.Padding

theorem doubling_height (d : ℕ) : (Setup.doubling d).1 = height d := by
  rw [Setup.doubling_eq]
  rfl

/-- Allow 64 scalar and indexed operations per label and slot bit. The extra
unit for each slot covers list generation, initialization and the two table
writes. At each bit, compute both the address and its parent by the same
doubling and addition recurrence. At level i all preceding lists in its
construction together have fewer than 2^i entries. The sum charges all depths,
including the root and the padded leaves. -/
def setupWork (m d : ℕ) :=
  (Setup.doubling d).2 + 64 * ((labels m).length +
    ∑ i ∈ Finset.range (height d + 1), (i + 1) * (slots i).length)

private theorem slot_work {d : ℕ} (hd : 0 < d) :
    (∑ i ∈ Finset.range (height d + 1), (i + 1) * (slots i).length) ≤
      (height d + 1) * ((height d + 1) * (2 * d)) := by
  calc
    _ ≤ ∑ _i ∈ Finset.range (height d + 1), (height d + 1) * (2 * d) := by
      apply Finset.sum_le_sum
      intro i hi
      have he : i ≤ height d := Nat.le_of_lt_succ (Finset.mem_range.mp hi)
      rw [slots_length]
      exact Nat.mul_le_mul (Nat.succ_le_succ he)
        ((Nat.pow_le_pow_right (by decide : 0 < 2) he).trans (width_le hd))
    _ = _ := by rw [Finset.sum_const, Finset.card_range, smul_eq_mul]

theorem setupWork_le (m : ℕ) {d : ℕ} (hd : 0 < d) :
    setupWork m d ≤ (m + d + 1) * (256 * (height d + 1) ^ 2) := by
  rw [setupWork, Setup.doubling_eq, labels_length]
  let H := height d + 1
  have h : H ≤ H ^ 2 := by rw [sq]; exact Nat.le_mul_of_pos_right _ (Nat.succ_pos _)
  have h' : 1 ≤ H ^ 2 := le_trans (Nat.succ_pos _) h
  calc
    _ ≤ 8 * H ^ 2 + 64 * (2 * m * H ^ 2 + H * (H * (2 * d))) :=
      Nat.add_le_add (Nat.mul_le_mul_left _ h) (Nat.mul_le_mul_left _
        (Nat.add_le_add (Nat.le_mul_of_pos_right _ h') (slot_work hd)))
    _ = (8 + 128 * m + 128 * d) * H ^ 2 := by ring
    _ ≤ ((m + d + 1) * 256) * H ^ 2 := Nat.mul_le_mul_right _ (by omega)
    _ = _ := by rw [Nat.mul_assoc]

end WalshSigns.Scan.Padding

module

public import KVReads.Li.Grid
public import KVReads.Halfspace.Tree.Wire

/-!
# Fixed packets plus one directed evaluation

Use the same tariff as the integer index. Each aligned packet includes
its transfer bits and 256 operations per entry of a 129 by 129 array.
A signed operation costs 128 times the cube of the slot width, allowing
schoolbook arithmetic, division and Euclidean normalization. A power
of two takes a zeroed slot and a set bit. The evaluator has its own
bit meter in addition to this allowance.
-/

@[expose] public section

namespace KVReads.Li.Cost

open Halfspace.Wire (fixedBits fixedCost fixedConstant margin)

variable {w p : ℕ} {δ : ℚ}

/-- One directed weight at the requested precision and the surrounding
packet operations. The same tariff applies in the prepass and at emission. -/
def evaluate (w p : ℕ) (δ : ℚ) := 8 * fixedCost w + (Weight.run δ p).2

theorem minimum_tariff (B m H b e : ℕ) : 4096*1024 ≤ tariffBits B m H b e := by
  unfold tariffBits operandBits
  omega

theorem packet_transfers (w : ℕ) : 1024 * (8 * (w+margin)) ≤ 8 * fixedCost w := by
  rw [Nat.mul_left_comm]
  exact Nat.mul_le_mul_left _ (Nat.le_add_right ..)

private theorem reservation (hw : 4096*1024 ≤ w) :
    8 * fixedCost w + 1024 * (4*w+1)^6 ≤ w^degree := by
  have hp : 0 < w := by omega
  have hc : 8 * fixedConstant * 2^3 + 1024 * 5^6 ≤ w^4 :=
    le_trans (by decide) (Nat.pow_le_pow_left hw 4)
  calc
    _ ≤ 8 * (fixedConstant * (2*w)^3) + 1024 * (5*w)^6 := by
      refine Nat.add_le_add (Nat.mul_le_mul_left _ ((Halfspace.Wire.fixedCost_le le_rfl).trans ?_))
        (Nat.mul_le_mul_left _ (Nat.pow_le_pow_left (by omega) _))
      exact Nat.mul_le_mul_left _ (Nat.pow_le_pow_left (by omega) _)
    _ = 8 * fixedConstant * 2^3 * w^3 + 1024 * 5^6 * w^6 := by ring
    _ ≤ (8 * fixedConstant * 2^3 + 1024 * 5^6) * w^6 := by
      rw [Nat.add_mul]
      exact Nat.add_le_add (Nat.mul_le_mul_left _ (Nat.pow_le_pow_right hp (by decide))) le_rfl
    _ ≤ w^4 * w^6 := Nat.mul_le_mul_right _ hc
    _ = w^degree := by rw [← pow_add]; rfl

theorem packets_le (hw : 4096*1024 ≤ w) : 8 * fixedCost w ≤ w^degree :=
  (Nat.le_add_right ..).trans (reservation hw)

theorem packet_fee (hw : 4096*1024 ≤ w) (hf : Weight.frame δ p ≤ 4*w) :
    8 * fixedCost w + (Weight.run δ p).2 ≤ w^degree :=
  (Nat.add_le_add le_rfl (Weight.polynomial_fee hf)).trans (reservation hw)

end KVReads.Li.Cost

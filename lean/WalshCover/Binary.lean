module

public import WalshCover.Binary.TestMatrix

/-! The two-sign rank obstruction over the binary field. -/

@[expose] public section
namespace WalshCover

open Matrix

namespace Binary

variable {X : Type*} [DecidableEq X] {B C : Matrix X X (ZMod 2)}

/-- Writing `E = B + C` makes each term contain the lower-degree matrix. -/
theorem twoSignIdentity (hB : B ⊙ Bᵀ = 1) (hC : C ⊙ Cᵀ = 0) :
    1 = (B + C) ⊙ Bᵀ + C ⊙ (B + C)ᵀ := by
  rw [add_hadamard, transpose_add, hadamard_add, hB, hC, add_zero, add_assoc,
    ZModModule.add_self, add_zero]

/-- Take ranks in the two-sign identity. -/
theorem card_le_of_identity [Fintype X] {E : Matrix X X (ZMod 2)} {L D : ℕ}
    (hI : 1 = E ⊙ Bᵀ + C ⊙ Eᵀ) (hB : B.rank ≤ D) (hC : C.rank ≤ D) (hE : E.rank ≤ L) :
    Fintype.card X ≤ 2 * L * D := by
  calc
    Fintype.card X = (1 : Matrix X X (ZMod 2)).rank := rank_one.symm
    _ = (E ⊙ Bᵀ + C ⊙ Eᵀ).rank := congrArg Matrix.rank hI
    _ ≤ (E ⊙ Bᵀ).rank + (C ⊙ Eᵀ).rank := rank_add_le _ _
    _ ≤ E.rank * Bᵀ.rank + C.rank * Eᵀ.rank :=
      Nat.add_le_add (rank_hadamard_le _ _) (rank_hadamard_le _ _)
    _ ≤ L * D + D * L := by
      rw [rank_transpose, rank_transpose]
      exact Nat.add_le_add (Nat.mul_le_mul hE hB) (Nat.mul_le_mul hC hE)
    _ = 2 * L * D := by rw [Nat.mul_comm D L, ← two_mul, Nat.mul_assoc]

end Binary

open Binary

/-- Suppose both parities occur in the union of the neighborhoods of any two distinct
left vertices. Nonempty neighborhoods of size at most two then bound the left part.
The labels may be restricted to arbitrary subsets of the binary cube. -/
theorem twoSignBound {X Y : Type} [Fintype X] {a : ℕ}
    (p : X → Fin a → ZMod 2) (q : Y → Fin a → ZMod 2) (N : X → Finset Y)
    (hne : ∀ x, (N x).Nonempty) (hdeg : ∀ x, (N x).card ≤ 2)
    (hpair : ∀ x z, x ≠ z → ∀ b : ZMod 2,
      ∃ y, (y ∈ N x ∨ y ∈ N z) ∧ (∑ i, (p x i + p z i) * q y i) = b) :
    Fintype.card X ≤ 2 * (1 + a) * (1 + a + Nat.choose a 2) := by
  classical
  let B := testMatrix p q N 1
  let C := testMatrix p q N 0
  let E := B + C
  have hB : B ⊙ Bᵀ = 1 := hadamard_B p q N fun x z h => hpair x z h 1
  have hC : C ⊙ Cᵀ = 0 := hadamard_C p q N hne fun x z h => hpair x z h 0
  have hI : 1 = E ⊙ Bᵀ + C ⊙ Eᵀ := twoSignIdentity hB hC
  have quadratic (b) : (testMatrix p q N b).rank ≤ 1 + a + Nat.choose a 2 := by
    simpa [Finset.sum_range_succ] using rank_testMatrix_le p q N hdeg b
  have affine : E.rank ≤ 1 + a := by
    simpa [Finset.sum_range_succ] using rank_sum_testMatrix_le p q N (d := 1) hdeg
  exact card_le_of_identity hI (quadratic 1) (quadratic 0) affine

end WalshCover

module

public import WalshCover.Binary.Monomials
public import WalshCover.Binary.Rank

/-! The binary neighborhood products and their row degrees. -/

@[expose] public section
namespace WalshCover.Binary

open Finset Matrix

variable {X Y : Type*} {a : ℕ} (p : X → Fin a → ZMod 2) (q : Y → Fin a → ZMod 2)
  (N : X → Finset Y)

/-- Fixing `x` and `y` leaves an affine function of the label of `z`. -/
def parityRow (x : X) (y : Y) : X → ZMod 2 :=
  fun z => ∑ i, (p x i + p z i) * q y i

theorem parityRow_mem (x : X) (y : Y) : parityRow p q x y ∈ evalSpace p 1 := by
  have expand : parityRow p q x y =
      ∑ i, q y i • (p x i • (1 : X → ZMod 2) + fun z => p z i) := by
    funext z
    simp only [parityRow, Finset.sum_apply, Pi.smul_apply, Pi.add_apply,
      smul_eq_mul, Pi.one_apply, mul_one, mul_comm]
  rw [expand]
  exact sum_mem fun i _ => Submodule.smul_mem _ _
    (add_mem (Submodule.smul_mem _ _ (one_mem_evalSpace p 1)) (coord_mem_evalSpace p i))

/-- `b = 1` gives the manuscript's `B`, and `b = 0` gives `C`.
A neighbor witnessing parity `b` makes the corresponding entry zero. -/
def testMatrix (b : ZMod 2) : Matrix X X (ZMod 2) :=
  Matrix.of fun x => ∏ y ∈ N x, (b • (1 : X → ZMod 2) + parityRow p q x y)

theorem testMatrix_apply (b : ZMod 2) (x z : X) :
    testMatrix p q N b x z = ∏ y ∈ N x, (b + ∑ i, (p x i + p z i) * q y i) := by
  simp [testMatrix, parityRow, Finset.prod_apply]

private theorem testMatrix_mul_swap (b : ZMod 2) (x z : X)
    (h : ∃ y, (y ∈ N x ∨ y ∈ N z) ∧ (∑ i, (p x i + p z i) * q y i) = b) :
    testMatrix p q N b x z * testMatrix p q N b z x = 0 := by
  obtain ⟨y, hy, hp⟩ := h
  have hp' : (∑ i, (p z i + p x i) * q y i) = b := by simpa only [add_comm] using hp
  rw [testMatrix_apply, testMatrix_apply, mul_eq_zero]
  rcases hy with hy | hy
  · exact .inl (prod_eq_zero hy (by rw [hp, ZModModule.add_self]))
  · exact .inr (prod_eq_zero hy (by rw [hp', ZModModule.add_self]))

/-- Parity one somewhere in either neighborhood implies `B ⊙ Bᵀ = I`. -/
theorem hadamard_B [DecidableEq X]
    (h : ∀ x z, x ≠ z → ∃ y, (y ∈ N x ∨ y ∈ N z) ∧ (∑ i, (p x i + p z i) * q y i) = 1) :
    testMatrix p q N 1 ⊙ (testMatrix p q N 1)ᵀ = 1 := by
  ext x z
  rw [hadamard_apply, transpose_apply, Matrix.one_apply]
  by_cases hxz : x = z
  · subst z
    simp [testMatrix_apply, ZModModule.add_self]
  · rw [ite_eq_right hxz]
    exact testMatrix_mul_swap p q N 1 x z (h x z hxz)

/-- For `C ⊙ Cᵀ = 0` the diagonal needs a neighbor as well. -/
theorem hadamard_C (hne : ∀ x, (N x).Nonempty)
    (h : ∀ x z, x ≠ z → ∃ y, (y ∈ N x ∨ y ∈ N z) ∧ (∑ i, (p x i + p z i) * q y i) = 0) :
    testMatrix p q N 0 ⊙ (testMatrix p q N 0)ᵀ = 0 := by
  ext x z
  apply testMatrix_mul_swap p q N 0 x z
  by_cases hxz : x = z
  · subst z
    obtain ⟨y, hy⟩ := hne x
    exact ⟨y, .inl hy, by simp [ZModModule.add_self]⟩
  · exact h x z hxz

variable [Fintype X]

/-- Each row is a product of at most `d` affine functions. -/
theorem rank_testMatrix_le {d : ℕ} (hdeg : ∀ x, (N x).card ≤ d) (b : ZMod 2) :
    (testMatrix p q N b).rank ≤ ∑ k ∈ range (d + 1), a.choose k := by
  refine (rank_le_of_rows _ _ ?_).trans (finrank_evalSpace_le p d)
  exact fun x => evalSpace_mono p (hdeg x) (prod_mem_evalSpace p (N x) _ fun y =>
    add_mem (Submodule.smul_mem _ b (one_mem_evalSpace p 1)) (parityRow_mem p q x y))

/-- Cancellation lowers the degree of the rows of `E = B + C` by one. -/
theorem rank_sum_testMatrix_le {d : ℕ} (hdeg : ∀ x, (N x).card ≤ d + 1) :
    (testMatrix p q N 1 + testMatrix p q N 0).rank ≤ ∑ k ∈ range (d + 1), a.choose k := by
  refine (rank_le_of_rows _ _ ?_).trans (finrank_evalSpace_le p d)
  intro x
  simp only [testMatrix, row_add, row_of, Pi.add_apply, one_smul, zero_smul, zero_add]
  exact degree_drop p (N x) (hdeg x) (parityRow p q x) (parityRow_mem p q x)

end WalshCover.Binary

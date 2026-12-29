module

public import WalshSigns.ExactReplay.Quantization
public import Mathlib.Data.Finset.Lattice.Fold
public import Mathlib.Data.Matrix.Mul

/-! H2. The W1A4 prediction on the edge inputs vanishes for every sign Hadamard. -/

@[expose] public section
namespace WalshSigns.Circulant

open Finset Matrix

/-- Raw activation in one row. The last two signs include the mask and the edge label. -/
def edgeEntry (r : ℕ) (q a b : ℤ) : ℤ :=
  let k := 16 + 2 * (r : ℤ)
  q + k * a + (32 - k) * b

/-- Check both orientations of each sign pattern at all five coefficients.
At peak 33 the doubled clipped code is linear in the last two signs. -/
private theorem edge_row {q a b : ℤ} (hq : q = 1 ∨ q = -1) (ha : a = 1 ∨ a = -1)
    (hb : b = 1 ∨ b = -1) (r : Fin 5) :
    let z := edgeEntry r.val q a b
    z.natAbs ≤ 33 ∧ (q = a → q = b → z.natAbs = 33) ∧
      2 * ExactReplay.int4Code (70 * (z : ℚ) / (9 * 33)) =
        (7 + (r.val : ℤ)) * a + (7 - (r.val : ℤ)) * b := by
  revert r
  rcases hq with rfl | rfl <;> rcases ha with rfl | rfl <;> rcases hb with rfl | rfl <;>
    decide +kernel

variable {ι : Type*} [Fintype ι] [Nonempty ι] {q a b : ι → ℤ}

/-- The summand is four on rows with three equal signs and zero elsewhere.
Orthogonality makes its sum the number of rows. -/
private theorem exists_aligned (hq : ∀ i, q i = 1 ∨ q i = -1)
    (ha : ∀ i, a i = 1 ∨ a i = -1) (hb : ∀ i, b i = 1 ∨ b i = -1)
    (hqa : q ⬝ᵥ a = 0) (hqb : q ⬝ᵥ b = 0) (hab : a ⬝ᵥ b = 0) :
    ∃ i, q i = a i ∧ q i = b i := by
  have h : ∑ i, (1 + q i * a i + q i * b i + a i * b i) ≠ 0 := by
    unfold dotProduct at hqa hqb hab
    simp [sum_add_distrib, hqa, hqb, hab, Fintype.card_ne_zero]
  obtain ⟨i, _, hi⟩ := exists_ne_zero_of_sum_ne_zero h
  refine ⟨i, ?_⟩
  rcases hq i with hq | hq <;> rcases ha i with ha | ha <;> rcases hb i with hb | hb <;>
    rw [hq, ha, hb] at hi ⊢ <;> revert hi <;> decide

/-- For any three pairwise orthogonal raw sign columns and `k = 16 + 2r`, the
absolute peak is 33 and the binary weight has zero dot product with the actual
nearest-even, clipped activation codes at step `9H / 70`. -/
theorem hadamard_edge_zero (hq : ∀ i, q i = 1 ∨ q i = -1)
    (ha : ∀ i, a i = 1 ∨ a i = -1) (hb : ∀ i, b i = 1 ∨ b i = -1)
    (hqa : q ⬝ᵥ a = 0) (hqb : q ⬝ᵥ b = 0) (hab : a ⬝ᵥ b = 0)
    {r : ℕ} (hr : r ≤ 4) :
    let z (i : ι) := edgeEntry r (q i) (a i) (b i)
    let H := univ.sup fun i => (z i).natAbs
    H = 33 ∧ q ⬝ᵥ (fun i => ExactReplay.int4Code (70 * (z i : ℚ) / (9 * H))) = 0 := by
  intro z H
  have row (i : ι) := edge_row (hq i) (ha i) (hb i) ⟨r, Nat.lt_succ_of_le hr⟩
  have hpeak : H = 33 := by
    refine le_antisymm (Finset.sup_le_iff.mpr fun i _ => (row i).1) ?_
    obtain ⟨i, hia, hib⟩ := exists_aligned hq ha hb hqa hqb hab
    exact le_sup_of_le (mem_univ i) ((row i).2.1 hia hib).symm.le
  refine ⟨hpeak, ?_⟩
  rw [hpeak, Nat.cast_ofNat]
  have hc : (2 : ℤ) • (fun i => ExactReplay.int4Code (70 * (z i : ℚ) / (9 * 33))) =
      (7 + (r : ℤ)) • a + (7 - (r : ℤ)) • b := by
    funext i
    simp only [Pi.smul_apply, smul_eq_mul, Pi.add_apply]
    exact (row i).2.2
  have hd := congrArg (dotProduct q) hc
  simp only [dotProduct_smul, dotProduct_add, hqa, hqb, smul_eq_mul, mul_zero, zero_add] at hd
  exact (mul_eq_zero.mp hd).resolve_left (by decide)

end WalshSigns.Circulant

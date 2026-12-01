module

public import KVReads.Moments.History
public import Mathlib.Algebra.Group.ForwardDiff
public import Mathlib.Data.Nat.Choose.Sum

/-! Binomially repeated rows, their vanishing signed moments, and their exponential sums. -/

@[expose] public section

namespace KVReads.Moments.Parity

open scoped BigOperators

/-- The baseline has one row per subset of an `r + 1` element set.  A level contains
the subsets of cardinality `j`; its binomial multiplicity is built into the row type. -/
abbrev Row (r : ℕ) :=
  Fin (2 ^ (6 - r)) × (j : Fin (r + 2)) × Fin ((r + 1).choose j)

def level {r : ℕ} (i : Row r) : ℕ := i.2.1

def keyInteger {r : ℕ} (i : Row r) : ℤ := 2 * (level i : ℤ) - (r + 1 : ℕ)

def valueInteger {r : ℕ} (i : Row r) : ℤ := (-1) ^ (r + 1 - level i)

instance rowNonempty (r : ℕ) : Nonempty (Row r) :=
  ⟨⟨⟨0, by positivity⟩, ⟨0, by omega⟩, ⟨0, by simp⟩⟩⟩

theorem card_row {r : ℕ} (hr : r ≤ 6) : Fintype.card (Row r) = 128 := by
  simp only [Row, Fintype.card_prod, Fintype.card_sigma, Fintype.card_fin]
  rw [Fin.sum_univ_eq_sum_range, Nat.sum_range_choose, ← pow_add,
    show 6 - r + (r + 1) = 7 by omega]
  norm_num

theorem keyInteger_bounds {r : ℕ} (i : Row r) :
    -((r + 1 : ℕ) : ℤ) ≤ keyInteger i ∧ keyInteger i ≤ (r + 1 : ℕ) := by
  have hj : level i ≤ r + 1 := Nat.le_of_lt_succ i.2.1.isLt
  unfold keyInteger
  omega

theorem valueInteger_cases {r : ℕ} (i : Row r) : valueInteger i = 1 ∨ valueInteger i = -1 := by
  unfold valueInteger
  rw [neg_one_pow_eq_ite]
  split <;> simp

/-- Summing over the actual rows gives the binomial masses and the common replication factor. -/
theorem sum_by_level {R : Type*} [Semiring R] (r : ℕ) (f : ℕ → R) :
    (∑ i : Row r, f (level i)) =
      (2 ^ (6 - r) : R) * ∑ j ∈ Finset.range (r + 2), ((r + 1).choose j : R) * f j := by
  simp only [Row, level, Fintype.sum_prod_type, Fintype.sum_sigma, Finset.sum_const,
    Finset.card_univ, Fintype.card_fin, nsmul_eq_mul, Nat.cast_pow, Nat.cast_ofNat]
  rw [Fin.sum_univ_eq_sum_range (fun j ↦ ((r + 1).choose j : R) * f j)]

noncomputable section

/-- Evaluate the order-`n` finite difference at `-n/2` and rescale each monomial. -/
private theorem binomial_moment_zero (n d : ℕ) (hd : d < n) (h : ℝ) :
    ∑ j ∈ Finset.range (n + 1), (n.choose j : ℝ) *
      (((2 * (j : ℝ) - n) * h) ^ d * (-1) ^ (n - j)) = 0 := by
  have hdif := fwdDiff_iter_eq_sum_shift (1 : ℝ) (fun x : ℝ ↦ x ^ d) n (-(n : ℝ) / 2)
  rw [fwdDiff_iter_pow_eq_zero_of_lt hd] at hdif
  simp only [Pi.zero_apply, nsmul_eq_mul, mul_one, zsmul_eq_mul, Int.cast_mul, Int.cast_pow,
    Int.cast_neg, Int.cast_one, Int.cast_natCast] at hdif
  calc
    _ = (2 * h) ^ d * ∑ j ∈ Finset.range (n + 1),
          (-1 : ℝ) ^ (n-j) * (n.choose j : ℝ) * (-(n : ℝ) / 2 + j) ^ d := by
      rw [Finset.mul_sum]
      refine Finset.sum_congr rfl fun j _ ↦ ?_
      rw [show (2 * (j : ℝ) - n) * h = (2*h) * (-(n : ℝ)/2 + j) by ring, mul_pow]
      ring
    _ = 0 := by rw [← hdif, mul_zero]

theorem signed_moment_zero {r d : ℕ} (hd : d ≤ r) (h : ℝ) :
    (∑ i : Row r, ((keyInteger i : ℝ) * h) ^ d * (valueInteger i : ℝ)) = 0 := by
  simp only [keyInteger, valueInteger, Int.cast_sub, Int.cast_mul, Int.cast_ofNat,
    Int.cast_natCast, Int.cast_pow, Int.cast_neg, Int.cast_one]
  rw [sum_by_level r (fun j ↦ ((2 * (j : ℝ) - (r+1 : ℕ)) * h) ^ d * (-1) ^ (r+1-j)),
    binomial_moment_zero (r+1) d (by omega), mul_zero]

private theorem exp_level (n j : ℕ) (hj : j ≤ n) (h : ℝ) :
    Real.exp ((2 * (j : ℝ) - n) * h) =
      Real.exp h ^ j * Real.exp (-h) ^ (n - j) := by
  rw [← Real.exp_nat_mul, ← Real.exp_nat_mul, ← Real.exp_add, Nat.cast_sub hj]
  congr 1
  ring

private theorem binomial_exp (n : ℕ) (h t : ℝ) :
    (∑ j ∈ Finset.range (n+1), (n.choose j : ℝ) *
      (Real.exp ((2*(j : ℝ)-n)*h) * t ^ (n-j))) =
        (Real.exp h + t * Real.exp (-h)) ^ n := by
  rw [add_pow]
  refine Finset.sum_congr rfl fun j hj ↦ ?_
  rw [exp_level n j (by simpa [Nat.lt_succ_iff] using Finset.mem_range.mp hj), mul_pow]
  ring

theorem exp_sum (r : ℕ) (h : ℝ) :
    (∑ i : Row r, Real.exp ((keyInteger i : ℝ) * h)) =
      2 ^ (6 - r) * (Real.exp h + Real.exp (-h)) ^ (r + 1) := by
  simp only [keyInteger, Int.cast_sub, Int.cast_mul, Int.cast_ofNat, Int.cast_natCast]
  rw [sum_by_level r (fun j ↦ Real.exp ((2 * (j : ℝ) - (r+1 : ℕ)) * h))]
  congr 1
  simpa using binomial_exp (r+1) h 1

theorem signed_exp_sum (r : ℕ) (h : ℝ) :
    (∑ i : Row r, Real.exp ((keyInteger i : ℝ) * h) * (valueInteger i : ℝ)) =
      2 ^ (6 - r) * (Real.exp h - Real.exp (-h)) ^ (r + 1) := by
  simp only [keyInteger, valueInteger, Int.cast_sub, Int.cast_mul, Int.cast_ofNat,
    Int.cast_natCast, Int.cast_pow, Int.cast_neg, Int.cast_one]
  rw [sum_by_level r (fun j ↦ Real.exp ((2 * (j : ℝ) - (r+1 : ℕ)) * h) * (-1) ^ (r+1-j))]
  congr 1
  simpa [sub_eq_add_neg] using binomial_exp (r+1) h (-1)

end
end KVReads.Moments.Parity

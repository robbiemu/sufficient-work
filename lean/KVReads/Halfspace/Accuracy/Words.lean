module

public import KVReads.Halfspace.Accuracy.Rounding
public import KVReads.SharedMarks.ChargedPayloadWork

/-! From the accumulated integers to actual IEEE binary32 words. The reader
receives one total and one signed sum per coordinate. Row sums appearing in
the lemmas are specifications of those integers, never inputs to the rounder. -/

@[expose] public section

namespace KVReads.Halfspace

open SharedMarks.ChargedWords
open SharedMarks.ChargedPayloadWork (roundRatio roundRatio_word)

variable {n d p : ℕ} {c : Fin n → ℕ}

/-- Run the paid cross-product search on each coordinate. The common
denominator includes the BF16 value scale. The coefficient scale cancels. -/
def roundSums (total : ℕ) (num : Fin d → ℤ) (j : Fin d) : Word × ℕ :=
  roundRatio (num j) (total * 2^133)

def emitSums (total : ℕ) (num : Fin d → ℤ) : Fin d → Word :=
  fun j => (roundSums total num j).1

theorem emitSums_eq_roundRat {total : ℕ} (ht : 0 < total) (num : Fin d → ℤ) (j : Fin d) :
    emitSums total num j = roundRat ((num j : ℚ) / (total * 2^133 : ℕ)) :=
  roundRatio_word _ (Nat.mul_pos ht (by positivity))

/-- The midpoint decision on the integer sums chooses the even low bit. -/
theorem emitSums_midpoint_even {total : ℕ} (ht : 0 < total) (num : Fin d → ℤ) (j : Fin d) :
    let x : ℚ := (num j : ℚ) / (total * 2^133 : ℕ)
    lower |x| + 1 < magnitudeCount →
    2*|x| = magnitude (lower |x|) + magnitude (lower |x|+1) →
    (emitSums total num j).fraction.val % 2 = 0 := by
  rw [emitSums_eq_roundRat ht]
  exact roundRat_midpoint_even _

theorem coefficient_total_pos (ht : 0 < ∑ i, (c i : ℝ) / 2^p) : 0 < ∑ i, c i := by
  rw [← Finset.sum_div] at ht
  have h : 0 < ∑ i, (c i : ℝ) := (div_pos_iff_of_pos_right (by positivity)).mp ht
  exact_mod_cast h

/-- Nearest-even rounding of the approximate mean, as word equality. -/
theorem emitSums_eq_roundReal (ht : 0 < ∑ i, c i) (v : Fin n → Fin d → ℤ)
    (p : ℕ) (j : Fin d) :
    emitSums (∑ i, c i) (fun j => ∑ i, (c i:ℤ) * v i j) j =
      roundReal (mean (fun i => (c i:ℝ) / 2^p) (unitValues v) j) := by
  rw [emitSums_eq_roundRat ht, ← roundRat_cast]
  congr 1
  rw [mean_apply]
  push_cast
  simp only [prob, ← Finset.sum_div]
  rw [Finset.sum_div]
  have h : 0 < ∑ i, (c i:ℝ) := by exact_mod_cast ht
  refine Finset.sum_congr rfl fun i _ => ?_
  simp only [unitValues, WithLp.ofLp_toLp]
  field_simp
  norm_num

theorem decoded_emitSums (ht : 0 < ∑ i, c i) (v : Fin n → Fin d → ℤ) (p : ℕ) :
    decoded (emitSums (∑ i, c i) (fun j => ∑ i, (c i:ℤ) * v i j)) =
      rounded (mean (fun i => (c i:ℝ) / 2^p) (unitValues v)) := by
  exact congrArg decoded (funext (emitSums_eq_roundReal ht v p))

/-- Any decoded zero vector is encoded with all bits clear. This includes
underflow of negative inputs to the converter. -/
theorem emitSums_zero_bits {total : ℕ} (ht : 0 < total) {num : Fin d → ℤ}
    (h : decoded (emitSums total num) = 0) (j : Fin d) :
    (emitSums total num j).bits = 0 := by
  have hz : (emitSums total num j).decode (K := ℝ) = 0 :=
    congrArg (fun y : EuclideanSpace ℝ (Fin d) => y j) h
  have hr : (emitSums total num j).rank.val = 0 := by
    apply (magnitude_strictMono (K := ℝ)).injective
    rw [← Word.abs_decode, hz, abs_zero]
    simp
  have hs : (emitSums total num j).negative = false := by
    rw [emitSums_eq_roundRat ht] at hr ⊢
    exact roundWord_zero_sign _ hr
  apply BitVec.eq_of_toNat_eq
  rw [Word.bits_toNat, hs, hr]
  rfl

end KVReads.Halfspace

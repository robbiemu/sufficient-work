module

public import KVReads.Halfspace.Accuracy.Words

/-! Bit work of the actual per-coordinate integer rounders. These charges start
after the signed sums have been accumulated. They do not count index access. -/

@[expose] public section

namespace KVReads.Halfspace

open SharedMarks.ChargedExp (schoolbook schoolbook_le)
open SharedMarks.ChargedPayloadWork (roundRatio_operands roundRatio_work)
open SharedMarks.ChargedWords (magnitudeCount ticks)

variable {n d p : ℕ} {c : Fin n → ℕ} {v : Fin n → Fin d → ℤ}

/-- Total the comparison traces returned by the same calls that emit the
words. Also charge a fresh denominator multiplication and 32 output bits
for each coordinate, even when the implementation shares the denominator. -/
def emitSumsWork (total : ℕ) (num : Fin d → ℤ) : ℕ :=
  ∑ j, ((roundSums total num j).2 + schoolbook total (2^133) + 32)

/-- Common input bounds for the rank tests and their work receipt. -/
theorem emitSums_inputs (hv : ∀ i j, (v i j).natAbs ≤ 255 * 2^253)
    (hc : ∀ i, c i ≤ 2^p) :
    (∑ i, c i) ≤ 2^(n.size+p) ∧
    ∀ j, (∑ i, (c i:ℤ) * v i j).natAbs ≤ 2^(n.size+p+261) := by
  have ht : (∑ i, c i) ≤ 2^(n.size+p) := calc
    _ ≤ ∑ _i : Fin n, 2^p := Finset.sum_le_sum fun i _ => hc i
    _ = n * 2^p := by simp
    _ ≤ _ := by rw [pow_add]; exact Nat.mul_le_mul_right _ (Nat.lt_size_self n).le
  refine ⟨ht, fun j => ?_⟩
  calc
    _ ≤ ∑ i, ((c i:ℤ) * v i j).natAbs := Int.natAbs_sum_le _ _
    _ ≤ ∑ i, c i * 2^261 := Finset.sum_le_sum fun i _ => by
      rw [Int.natAbs_mul, Int.natAbs_natCast]
      apply Nat.mul_le_mul_left _ ((hv i j).trans ?_)
      rw [show (261 : ℕ) = 8 + 253 from rfl, pow_add]
      exact Nat.mul_le_mul_right _ (by decide)
    _ ≤ _ := by rw [← Finset.sum_mul, pow_add]; exact Nat.mul_le_mul_right _ ht

set_option exponentiation.threshold 512 in
private theorem denominator_bound {total B : ℕ} (ht : total ≤ 2^B) :
    total * 2^133 ≤ 2^(B+261) := by
  rw [pow_add]
  exact Nat.mul_le_mul ht (by decide)

/-- The scaled numerator, doubled midpoint numerator, and sum of adjacent
rank ticks times the denominator fit for every possible tested rank. -/
theorem emitSums_operands (hv : ∀ i j, (v i j).natAbs ≤ 255 * 2^253)
    (hc : ∀ i, c i ≤ 2^p) (j : Fin d) (k : ℕ) (hk : k < magnitudeCount) :
    let X := (∑ i, (c i:ℤ) * v i j).natAbs
    let D := (∑ i, c i) * 2^133
    X * 2^149 ≤ 2^(n.size+p+561) ∧ 2 * (X * 2^149) ≤ 2^(n.size+p+561) ∧
      (ticks k + ticks (k+1)) * D ≤ 2^(n.size+p+561) := by
  obtain ⟨ht, hn⟩ := emitSums_inputs hv hc
  exact roundRatio_operands _ _ _ _ (hn j) (denominator_bound ht) hk

/-- The rounding bill applies to supplied aggregates without charging for
any reread of individual rows. -/
theorem emitSumsWork_of_bounds {total B : ℕ} {num : Fin d → ℤ}
    (ht : total ≤ 2^B) (hn : ∀ j, (num j).natAbs ≤ 2^(B+261)) :
    emitSumsWork total num ≤ d * (404 * (B+564)^2) := by
  have hs := schoolbook_le (ht.trans (Nat.pow_le_pow_right (by decide) (Nat.le_add_right B 261)))
    (show 2^133 ≤ 2^(B+261) from Nat.pow_le_pow_right (by decide) (by omega))
  have hs' := hs.trans (Nat.pow_le_pow_left (show B+261+2 ≤ B+564 by omega) 2)
  have hbits : 32 ≤ (B+564)^2 := (show 32 ≤ 564^2 by decide).trans
    (Nat.pow_le_pow_left (by omega) 2)
  calc
    _ ≤ ∑ _j : Fin d, 404 * (B+564)^2 := by
      refine Finset.sum_le_sum fun j _ => ?_
      have hr : (roundSums total num j).2 ≤ 402 * (B+564)^2 :=
        roundRatio_work _ _ _ (hn j) (denominator_bound ht)
      omega
    _ = _ := by simp

/-- All coordinates, including the work of returning each FP32 word. -/
theorem emitSumsWork_le (hv : ∀ i j, (v i j).natAbs ≤ 255 * 2^253)
    (hc : ∀ i, c i ≤ 2^p) :
    emitSumsWork (∑ i, c i) (fun j => ∑ i, (c i:ℤ) * v i j) ≤
      d * (404 * (n.size+p+564)^2) := by
  obtain ⟨ht, hn⟩ := emitSums_inputs hv hc
  exact emitSumsWork_of_bounds ht hn

end KVReads.Halfspace

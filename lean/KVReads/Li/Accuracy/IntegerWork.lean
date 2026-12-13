module

public import KVReads.Li.Accuracy.Integer

/-!
# The bill for one integer coordinate

The supplied addresses and scaled weights have already been obtained by the
reader. This bill covers the two reductions and the FP32 conversion. In
addition to their arithmetic it reserves one width-squared tariff per address
for traversal and the coefficient maximum, and eight to combine the totals,
shift, test for zero, and pass the ratio to the rounding routine.

The arithmetic inside a reduction can depend on order. We first compare
`integerRun` with the charged reduction on **every** pair of enumerations,
then bound its order-independent receipt.
-/

@[expose] public section

namespace KVReads.Li.Accuracy

open KVReads.Moments.Parity (FiniteBF16)
open KVReads.SharedMarks.ChargedWords (Word)
open KVReads.SharedMarks.ChargedPayloadWork
  (Reduction reduce reduce_sums reduce_work reduce_bounds roundRatio_work)

variable {ι : Type*}

/-- Project only the arithmetic result of an ordered execution. -/
def totals (r : Reduction) : ℕ × ℤ := (r.total, r.numerator)

/-- The order-sensitive bill uses each actual partial sum in the arithmetic
tariff. It never forms a union or tests for repeated addresses. -/
def listRun (R hit : List ι) (b s : ℕ) (A : ι → ℕ)
    (v : ι → Fin 128 → FiniteBF16) (j : Fin 128) : Word × ℕ :=
  let r := reduce A (fun i => v i j) R
  let h := reduce (fun i => max (A i) s) (fun i => v i j) hit
  let out := finish (totals r + totals h)
  let n := R.length + hit.length
  (out.1, r.work + h.work + (n + 8) * (n.size + b + 564)^2 + out.2)

theorem totals_eq_accumulate [DecidableEq ι] (w : ι → ℕ) (v : ι → FiniteBF16)
    (rows : List ι) (hn : rows.Nodup) :
    totals (reduce w v rows) = accumulate rows.toFinset w v := by
  exact Prod.ext ((reduce_sums w v rows hn).1.trans (accumulate_total ..).symm)
    ((reduce_sums w v rows hn).2.trans (accumulate_numerator ..).symm)

private theorem reduction_charge (w : ι → ℕ) (v : ι → FiniteBF16) (rows : List ι)
    {n b : ℕ} (hlen : rows.length ≤ n) (hw : ∀ i, w i ≤ 2^b) :
    (reduce w v rows).work ≤ 13 * rows.length * (n.size + b + 564)^2 := by
  have hs := Nat.size_le_size hlen
  exact (reduce_work w v rows b (fun i _ => hw i)).trans
    (Nat.mul_le_mul_left _ (Nat.pow_le_pow_left (by omega) _))

/-- Every duplicate-free order computes the same word, and its charged
arithmetic fits the allowance of the two finite-set sums. -/
theorem listRun_spec [DecidableEq ι] (R hit : List ι) (b s : ℕ) (A : ι → ℕ)
    (v : ι → Fin 128 → FiniteBF16) (j : Fin 128)
    (hR : R.Nodup) (hh : hit.Nodup) (hs : s ≤ 2^b) (hA : ∀ i, A i ≤ 2^b) :
    (listRun R hit b s A v j).1 = (integerRun R.toFinset hit.toFinset b s A v j).1 ∧
    (listRun R hit b s A v j).2 ≤ (integerRun R.toFinset hit.toFinset b s A v j).2 := by
  have hr := reduction_charge A (fun i => v i j) R (Nat.le_add_right _ hit.length) hA
  have ht := reduction_charge (fun i => max (A i) s) (fun i => v i j) hit
    (Nat.le_add_left _ R.length) (fun i => max_le (hA i) hs)
  simp only [listRun, integerRun, totals_eq_accumulate _ _ R hR, totals_eq_accumulate _ _ hit hh,
    List.toFinset_card_of_nodup hR, List.toFinset_card_of_nodup hh, true_and]
  apply Nat.add_le_add_right
  exact (Nat.add_le_add_right (Nat.add_le_add hr ht) _).trans_eq (by ring)

/-- Bound every set sum by using the bounds for one arbitrary enumeration.
The enumeration here is only a witness for the proof. -/
theorem accumulate_bounds (rows : Finset ι) (w : ι → ℕ) (v : ι → FiniteBF16)
    {b : ℕ} (hw : ∀ i, w i ≤ 2^b) :
    (accumulate rows w v).1 ≤ rows.card * 2^b ∧
    (accumulate rows w v).2.natAbs ≤ rows.card * (2^b * 2^261) := by
  classical
  have heq := totals_eq_accumulate w v rows.toList rows.nodup_toList
  rw [Finset.toList_toFinset] at heq
  rw [← heq]
  simpa only [Finset.length_toList, totals] using
    reduce_bounds w v rows.toList b (fun i _ => hw i)

set_option exponentiation.threshold 512 in
private theorem finish_work (p : ℕ × ℤ) {n b : ℕ}
    (ht : p.1 ≤ n * 2^b) (hz : p.2.natAbs ≤ n * (2^b * 2^261)) :
    (finish p).2 ≤ 402 * (n.size + b + 564)^2 := by
  let B := n.size + b + 261
  have hn := (Nat.lt_size_self n).le
  have hN : p.2.natAbs ≤ 2^B := hz.trans <| calc
    _ ≤ 2^n.size * (2^b * 2^261) := Nat.mul_le_mul_right _ hn
    _ = _ := by rw [← mul_assoc, ← pow_add, ← pow_add]
  have hD : p.1 * 2^133 ≤ 2^B := calc
    _ ≤ (2^n.size * 2^b) * 2^261 :=
      Nat.mul_le_mul (ht.trans (Nat.mul_le_mul_right _ hn))
        (Nat.pow_le_pow_right (by decide) (by decide))
    _ = _ := by rw [← pow_add, ← pow_add]
  unfold finish
  split
  · exact roundRatio_work 0 1 B (by simp) (Nat.one_le_pow _ _ (by decide))
  · exact roundRatio_work _ _ B hN hD

/-- Per-coordinate bound for the actual finite-set implementation. The bit
length of the sum grows by at most the bit length of the number of terms. -/
theorem integerRun_work (R hit : Finset ι) (b s : ℕ) (A : ι → ℕ)
    (v : ι → Fin 128 → FiniteBF16) (j : Fin 128) (hs : s ≤ 2^b) (hA : ∀ i, A i ≤ 2^b) :
    (integerRun R hit b s A v j).2 ≤
      (14 * (R.card + hit.card) + 410) * ((R.card + hit.card).size + b + 564)^2 := by
  let r := accumulate R A (fun i => v i j)
  let h := accumulate hit (fun i => max (A i) s) (fun i => v i j)
  have hr := accumulate_bounds R A (fun i => v i j) hA
  have hh := accumulate_bounds hit (fun i => max (A i) s) (fun i => v i j)
    (fun i => max_le (hA i) hs)
  have ht : (r + h).1 ≤ (R.card + hit.card) * 2^b := by
    rw [Nat.add_mul]
    exact Nat.add_le_add hr.1 hh.1
  have hz : (r + h).2.natAbs ≤ (R.card + hit.card) * (2^b * 2^261) := by
    rw [Nat.add_mul]
    exact (Int.natAbs_add_le r.2 h.2).trans (Nat.add_le_add hr.2 hh.2)
  exact (Nat.add_le_add_left (finish_work (r + h) ht hz) _).trans_eq (by ring)

end KVReads.Li.Accuracy

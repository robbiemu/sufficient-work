module

public import KVReads.Halfspace.Accuracy.Cost

/-! Numerical guarantee for the integer halfspace reduction. Direct rounding
of the approximate weighted mean gives 1.439% of the original weighted RMS.
The weights here are row specifications for sums the index may supply in bulk. -/

@[expose] public section

namespace KVReads.Halfspace

open SharedMarks.ChargedWords

variable {n d p : ℕ} {w : Fin n → ℝ} {c : Fin n → ℕ} {v : Fin n → Fin d → ℤ}

/-- One head, any width. The exact weights have total at least one after the
maximum shift. The integer approximation can drop rows, even at nonzero weight.
The inequality covers zero RMS without dividing by it. -/
theorem emitSums_accuracy (hv : ∀ i j, (v i j).natAbs ≤ 255 * 2^253)
    (hw : ∀ i, 0 ≤ w i) (hD : 1 ≤ ∑ i, w i) (hp : 2 * (n:ℝ) / 2^p ≤ 1 / 2^23)
    (hc : ∀ i, 0 ≤ w i - (c i:ℝ) / 2^p ∧ w i - (c i:ℝ) / 2^p ≤ w i/90 + 2 / 2^p) :
    0 < ∑ i, c i ∧
    ‖decoded (emitSums (∑ i, c i) (fun j => ∑ i, (c i:ℤ) * v i j)) -
      mean w (unitValues v)‖ ≤ 1439 / 100000 * rms w (unitValues v) := by
  let u : Fin n → ℝ := fun i => (c i:ℝ) / 2^p
  have hu (i) : 0 ≤ u i := by unfold u; positivity
  have hdown (i) : u i ≤ w i := sub_nonneg.mp (hc i).1
  have hloss (i) : w i - u i ≤ w i/90 + 2 / 2^p := (hc i).2
  have hret := total_retained hD hp hloss
  have hD₀ := zero_lt_one.trans_le hD
  have hT := (mul_pos retainedFraction_pos hD₀).trans_le hret
  have ht := coefficient_total_pos (c := c) (p := p) hT
  refine ⟨ht, ?_⟩
  rw [decoded_emitSums ht v p]
  let y := mean u (unitValues v)
  let o := mean w (unitValues v)
  let M := rms w (unitValues v)
  have hmean := perturbed_mean_bound hw hD hp hu hdown hloss (unitValues v)
  have hround := (rounded_unitValues_bound hv hu hT.ne').trans
    (retained_rounding_budget hw hD₀ hu hdown hret (unitValues v))
  calc
    _ ≤ ‖rounded y - y‖ + ‖y - o‖ := by
      simpa only [dist_eq_norm] using dist_triangle (rounded y) y o
    _ ≤ 28 / 10000 * M + 1159 / 100000 * M := add_le_add hround hmean
    _ = 1439 / 100000 * M := by ring

/-- Strictly below 1.44% at positive original RMS. This and the zero result
apply directly to a certificate after replacing row sums by index replies. -/
theorem emitSums_strict {total : ℕ} {num : Fin d → ℤ} {a : Fin n → EuclideanSpace ℝ (Fin d)}
    (h : ‖decoded (emitSums total num) - mean w a‖ ≤ 1439 / 100000 * rms w a)
    (hM : 0 < rms w a) :
    ‖decoded (emitSums total num) - mean w a‖ < 144 / 10000 * rms w a :=
  h.trans_lt (mul_lt_mul_of_pos_right (by norm_num) hM)

private theorem mean_zero_of_rms_zero {a : Fin n → EuclideanSpace ℝ (Fin d)}
    (hw : ∀ i, 0 ≤ w i) (hM : rms w a = 0) : mean w a = 0 := by
  have hE : (∑ i, prob w i * ‖a i‖^2) = 0 := by rw [← rms_sq hw, hM]; norm_num
  refine Finset.sum_eq_zero fun i hi => ?_
  have h := (Finset.sum_eq_zero_iff_of_nonneg
    (fun i _ => mul_nonneg (prob_nonneg hw i) (sq_nonneg ‖a i‖))).mp hE i hi
  rcases mul_eq_zero.mp h with h | h
  · rw [h, zero_smul]
  · rw [norm_eq_zero.mp (sq_eq_zero_iff.mp h), smul_zero]

/-- At zero original RMS every emitted 32-bit pattern is canonical positive zero. -/
theorem emitSums_zero {total : ℕ} {num : Fin d → ℤ} {a : Fin n → EuclideanSpace ℝ (Fin d)}
    (hw : ∀ i, 0 ≤ w i) (ht : 0 < total)
    (h : ‖decoded (emitSums total num) - mean w a‖ ≤ 1439 / 100000 * rms w a)
    (hM : rms w a = 0) (j : Fin d) : (emitSums total num j).bits = 0 := by
  rw [mean_zero_of_rms_zero hw hM, hM, mul_zero, sub_zero] at h
  exact emitSums_zero_bits ht (norm_le_zero_iff.mp h) j

/-- The search compares all finite FP32 ranks. Its selected magnitude stays
within the largest BF16 endpoint 0x7f7f0000 and minimizes distance over
all finite words. See `emitSums_midpoint_even` for the tie decision. -/
theorem emitSums_capped_nearest
    (hv : ∀ i j, (v i j).natAbs ≤ 255 * 2^253) (ht : 0 < ∑ i, c i) (p : ℕ) (j : Fin d) :
    let x := emitSums (∑ i, c i) (fun j => ∑ i, (c i:ℤ) * v i j) j
    let y := mean (fun i => (c i:ℝ) / 2^p) (unitValues v) j
    x.rank.val ≤ 0x7f7f0000 ∧ ∀ z : Word, |x.decode - y| ≤ |z.decode - y| := by
  have hD : 0 < ∑ i, (c i:ℝ) / 2^p := by
    rw [← Finset.sum_div]
    exact div_pos (by exact_mod_cast ht) (by positivity)
  let y := mean (fun i => (c i:ℝ) / 2^p) (unitValues v) j
  have hy : |y| ≤ bfMax := mean_unitValues_in_box hv (fun _ => by positivity) hD.ne' j
  rw [emitSums_eq_roundReal ht v p j]
  refine ⟨?_, roundWord_nearest _⟩
  let last : Rank := ⟨0x7f7f0000, by decide⟩
  have hcap : magnitude (K := ℝ) last.val = bfMax := by
    norm_num [last, magnitude, ticks, fractions, bfMax]
  have h : abs (magnitude (roundReal y).rank.val - |y|) ≤ abs (magnitude last.val - |y|) :=
    chosen_nearest (abs_nonneg y) last
  rw [hcap, abs_of_nonneg (sub_nonneg.mpr hy)] at h
  change (roundReal y).rank.val ≤ last.val
  apply (magnitude_strictMono (K := ℝ)).le_iff_le.mp
  rw [hcap]
  exact (sub_le_sub_iff_right _).mp ((le_abs_self _).trans h)

end KVReads.Halfspace

module

public import KVReads.Halfspace.Accuracy.Weights
public import KVReads.SharedMarks.ChargedScores

/-! Direct rounding of a mean of values in BF16 integer units. Unlike a
strictly positive softmax, the binned mean can omit rows altogether. -/

@[expose] public section

namespace KVReads.Halfspace

open Moments.Parity (FiniteBF16)
open SharedMarks.ChargedWords
open SharedMarks.ChargedScores (units units_exact)

noncomputable section

variable {n d : ℕ} {w : Fin n → ℝ} {v : Fin n → Fin d → ℤ}

/-- The value lattice in the integer range sums has spacing 2⁻¹³³. -/
def unitValues (v : Fin n → Fin d → ℤ) (i : Fin n) : EuclideanSpace ℝ (Fin d) :=
  WithLp.toLp 2 fun j => (v i j : ℝ) / 2^133

/-- The signed integer rows decode to the values of the original finite words. -/
theorem unitValues_units (a : Fin n → Fin d → FiniteBF16) :
    unitValues (fun i j => units (a i j)) = values a := by
  funext i
  apply PiLp.ext
  intro j
  change (units (a i j) : ℝ) / 2^133 = ((a i j).toRat : ℝ)
  rw [units_exact]
  push_cast
  rfl

/-- The exact BF16 cap is important here. A plain 261-bit bound would also
allow some magnitudes beyond the FP32 range. -/
theorem native_units_bound (a : FiniteBF16) : (units a).natAbs ≤ 255 * 2^253 := by
  have h := (bf16_range a).1
  rw [units_exact] at h
  push_cast at h
  rw [abs_div, abs_of_pos (by positivity : (0:ℝ) < 2^133)] at h
  have h' := (div_le_iff₀ (by positivity)).mp h
  have hi : |units a| ≤ (255:ℤ) * 2^253 := by
    have hcap : (bfMax:ℝ) * 2^133 = 255 * 2^253 := by norm_num [bfMax]
    exact_mod_cast h'.trans_eq hcap
  rw [← Int.natCast_natAbs] at hi
  exact_mod_cast hi

private theorem unit_in_box {z : ℤ} (hz : z.natAbs ≤ 255 * 2^253) :
    |(z:ℝ) / 2^133| ≤ (bfMax:ℝ) := by
  rw [abs_div, abs_of_pos (by positivity : (0:ℝ) < 2^133), div_le_iff₀ (by positivity)]
  have hcap : (bfMax:ℝ) * 2^133 = 255 * 2^253 := by norm_num [bfMax]
  rw [hcap, ← Int.cast_abs, ← Int.natCast_natAbs]
  exact_mod_cast hz

private theorem unit_gap (z : ℤ) : |(z:ℝ) / 2^133| / 2^133 ≤ ((z:ℝ) / 2^133)^2 := by
  by_cases hz : z = 0
  · simp [hz]
  have hpos : 0 < |z| := abs_pos.mpr hz
  have h := mul_le_mul_of_nonneg_right (show 1 ≤ |z| by omega) (abs_nonneg z)
  rw [one_mul, ← sq, sq_abs] at h
  rw [abs_div, abs_of_pos (by positivity : (0:ℝ) < 2^133), div_pow, div_div, sq ((2:ℝ)^133)]
  exact div_le_div_of_nonneg_right (by exact_mod_cast h) (by positivity)

private theorem mean_abs_le (hw : ∀ i, 0 ≤ w i) (v : Fin n → Fin d → ℤ) (j : Fin d) :
    |mean w (unitValues v) j| ≤ ∑ i, prob w i * |unitValues v i j| := by
  rw [mean_apply]
  simpa only [abs_mul, abs_of_nonneg (prob_nonneg hw _)] using
    Finset.abs_sum_le_sum_abs (fun i => prob w i * unitValues v i j) Finset.univ

theorem mean_unitValues_in_box (hv : ∀ i j, (v i j).natAbs ≤ 255 * 2^253)
    (hw : ∀ i, 0 ≤ w i) (hD : (∑ i, w i) ≠ 0) (j : Fin d) :
    |mean w (unitValues v) j| ≤ bfMax := by
  refine (mean_abs_le hw v j).trans ?_
  calc
    _ ≤ ∑ i, prob w i * (bfMax:ℝ) := Finset.sum_le_sum fun i _ =>
      mul_le_mul_of_nonneg_left (unit_in_box (hv i j)) (prob_nonneg hw i)
    _ = _ := by rw [← Finset.sum_mul, sum_prob hD, one_mul]

/-- In the subnormal region use both zero and the local half-gap. Multiplying
the two error bounds makes the lattice lower bound pay for the absolute gap. -/
private theorem round_energy {x E : ℝ} (hbox : |x| ≤ bfMax)
    (hvar : x^2 ≤ E) (hgap : |x| / 2^133 ≤ E) :
    ((roundReal x).decode - x)^2 ≤ (1/2^17) * E := by
  by_cases hn : 1 / 2^126 ≤ |x|
  · have hr := (sq_le_sq₀ (abs_nonneg _) (by positivity)).2 (round_normal hn hbox)
    rw [sq_abs, div_pow, sq_abs] at hr
    linarith only [hr, hvar, sq_nonneg x]
  · obtain ⟨hz, hg⟩ := le_min_iff.mp (round_subnormal (lt_of_not_ge hn))
    have hr := mul_le_mul hg hz (abs_nonneg _) (by norm_num)
    rw [← sq, sq_abs] at hr
    linarith only [hr, hgap]

/-- Direct FP32 rounding of a mean with nonnegative weights, including zero coefficients. -/
theorem rounded_unitValues_bound (hv : ∀ i j, (v i j).natAbs ≤ 255 * 2^253)
    (hw : ∀ i, 0 ≤ w i) (hD : (∑ i, w i) ≠ 0) :
    ‖rounded (mean w (unitValues v)) - mean w (unitValues v)‖ ≤
      kappa * rms w (unitValues v) := by
  apply (sq_le_sq₀ (norm_nonneg _) (mul_nonneg kappa_nonneg (rms_nonneg _ _))).mp
  rw [EuclideanSpace.real_norm_sq_eq, mul_pow, kappa_sq, rms_sq hw]
  calc
    _ ≤ ∑ j, (1/2^17) * ∑ i, prob w i * (unitValues v i j)^2 := by
      refine Finset.sum_le_sum fun j _ => round_energy (mean_unitValues_in_box hv hw hD j) ?_ ?_
      · rw [mean_apply]
        simpa only [sum_prob hD, one_mul] using
          weighted_sum_sq (prob_nonneg hw) (fun i => unitValues v i j)
      · refine (div_le_div_of_nonneg_right (mean_abs_le hw v j) (by positivity)).trans ?_
        rw [Finset.sum_div]
        refine Finset.sum_le_sum fun i _ => ?_
        rw [mul_div_assoc]
        exact mul_le_mul_of_nonneg_left (unit_gap (v i j)) (prob_nonneg hw i)
    _ = _ := by
      rw [← Finset.mul_sum, Finset.sum_comm]
      simp only [EuclideanSpace.real_norm_sq_eq, Finset.mul_sum]

end
end KVReads.Halfspace

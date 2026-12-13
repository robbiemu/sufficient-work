module

public import KVReads.SharedMarks.ChargedWords

/-! Perturbation of a weighted mean by the one-sided integer weight errors.
The approximate weights may vanish. All norms use the original row vectors. -/

@[expose] public section

namespace KVReads.Halfspace

open SharedMarks.ChargedWords
open scoped InnerProductSpace

noncomputable section

variable {n d p : ℕ} {w u : Fin n → ℝ}

/-- Remaining mass fraction after the relative bin error and the additive grid error. -/
def retainedFraction : ℝ := 1 - 1 / 90 - 1 / 2^23

theorem retainedFraction_pos : 0 < retainedFraction := by norm_num [retainedFraction]

/-- The weighted second moment in unnormalized units. -/
theorem total_mul_rms_sq (hw : ∀ i, 0 ≤ w i) (hD : (∑ i, w i) ≠ 0)
    (v : Fin n → EuclideanSpace ℝ (Fin d)) :
    (∑ i, w i) * rms w v ^ 2 = ∑ i, w i * ‖v i‖ ^ 2 := by
  rw [rms_sq hw, Finset.mul_sum]
  exact Finset.sum_congr rfl fun i _ => by rw [prob, ← mul_assoc, mul_div_cancel₀ _ hD]

/-- Centering at the exact mean can only decrease the weighted second moment. -/
theorem centered_energy (hw : ∀ i, 0 ≤ w i) (hD : (∑ i, w i) ≠ 0)
    (v : Fin n → EuclideanSpace ℝ (Fin d)) :
    (∑ i, w i * ‖v i - mean w v‖ ^ 2) ≤ (∑ i, w i) * rms w v ^ 2 := by
  let o := mean w v
  have hi : (∑ i, w i * ⟪v i, o⟫_ℝ) = (∑ i, w i) * ‖o‖^2 := by
    have h := congrArg (fun a : EuclideanSpace ℝ (Fin d) => ⟪a, o⟫_ℝ) (total_smul_mean hD v)
    simpa only [o, sum_inner, real_inner_smul_left, real_inner_self_eq_norm_sq] using h.symm
  have hc (i : Fin n) : w i * ‖v i - o‖^2 =
      w i * ‖v i‖^2 - 2 * (w i * ⟪v i, o⟫_ℝ) + w i * ‖o‖^2 := by
    rw [norm_sub_sq_real]; ring
  change (∑ i, w i * ‖v i - o‖ ^ 2) ≤ _
  simp_rw [hc]
  rw [Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum,
    ← Finset.sum_mul, hi, total_mul_rms_sq hw hD]
  linarith only [mul_nonneg (Finset.sum_nonneg (s := Finset.univ) fun i _ => hw i) (sq_nonneg ‖o‖)]

theorem weighted_sum_sq {b : Fin n → ℝ} (hb : ∀ i, 0 ≤ b i) (x : Fin n → ℝ) :
    (∑ i, b i * x i)^2 ≤ (∑ i, b i) * (∑ i, b i * (x i)^2) :=
  Finset.sum_sq_le_sum_mul_sum_of_sq_le_mul (R := ℝ) Finset.univ
    (fun i _ => hb i) (fun i _ => mul_nonneg (hb i) (sq_nonneg _))
    (fun i _ => (show (b i * x i)^2 = b i * (b i * (x i)^2) by ring).le)

/-- Cauchy–Schwarz for a nonnegative portion of the original mass.
We use this both for all rows and for the small additive loss. -/
private theorem centered_portion (hw : ∀ i, 0 ≤ w i) (hD : 0 < ∑ i, w i)
    (v : Fin n → EuclideanSpace ℝ (Fin d))
    {b : Fin n → ℝ} (hb : ∀ i, 0 ≤ b i) (hbw : ∀ i, b i ≤ w i)
    {k : ℝ} (hk : 0 ≤ k) (hbk : ∑ i, b i ≤ k^2 * ∑ i, w i) :
    ∑ i, b i * ‖v i - mean w v‖ ≤ k * ((∑ i, w i) * rms w v) := by
  have hE : ∑ i, b i * ‖v i - mean w v‖^2 ≤ (∑ i, w i) * rms w v ^ 2 :=
    (Finset.sum_le_sum fun i _ => mul_le_mul_of_nonneg_right (hbw i)
      (sq_nonneg ‖v i - mean w v‖)).trans (centered_energy hw hD.ne' v)
  apply (sq_le_sq₀ (Finset.sum_nonneg fun i _ => mul_nonneg (hb i) (norm_nonneg _))
    (mul_nonneg hk (mul_nonneg hD.le (rms_nonneg w v)))).mp
  calc
    _ ≤ _ := weighted_sum_sq hb (fun i => ‖v i - mean w v‖)
    _ ≤ (k^2 * ∑ i, w i) * ((∑ i, w i) * rms w v ^ 2) :=
      mul_le_mul hbk hE (Finset.sum_nonneg fun i _ => mul_nonneg (hb i) (sq_nonneg _))
        (mul_nonneg (sq_nonneg _) hD.le)
    _ = _ := by ring

/-- Charge each row up to one relative bin loss, then at most two grid units. -/
theorem total_retained (hD : 1 ≤ ∑ i, w i) (hp : 2 * (n:ℝ) / 2^p ≤ 1 / 2^23)
    (hloss : ∀ i, w i - u i ≤ w i / 90 + 2 / 2^p) :
    retainedFraction * (∑ i, w i) ≤ ∑ i, u i := by
  have h := Finset.sum_le_sum (s := Finset.univ) fun i _ => hloss i
  rw [Finset.sum_sub_distrib, Finset.sum_add_distrib, ← Finset.sum_div,
    Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul,
    ← mul_div_assoc, mul_comm (n:ℝ) 2] at h
  unfold retainedFraction
  linarith

/-- Bound the lost centered numerator. The part beyond the relative allowance
is dominated by the original weights and has total mass at most 2n/2^p. -/
private theorem lost_centered_numerator (hw : ∀ i, 0 ≤ w i) (hD : 1 ≤ ∑ i, w i)
    (hp : 2 * (n:ℝ) / 2^p ≤ 1 / 2^23)
    (hu : ∀ i, 0 ≤ u i) (hloss : ∀ i, w i - u i ≤ w i / 90 + 2 / 2^p)
    (v : Fin n → EuclideanSpace ℝ (Fin d)) :
    ∑ i, (w i - u i) * ‖v i - mean w v‖ ≤
      (1 / 90 + 35 / 100000) * ((∑ i, w i) * rms w v) := by
  let b := fun i => max 0 (w i - u i - w i / 90)
  have hb (i) : 0 ≤ b i := le_max_left _ _
  have hbw (i) : b i ≤ w i := max_le (hw i) (by linarith only [hw i, hu i])
  have hbk : (∑ i, b i) ≤ (35/100000:ℝ)^2 * ∑ i, w i := by
    calc
      _ ≤ ∑ _i : Fin n, (2:ℝ) / 2^p := Finset.sum_le_sum fun i _ =>
        max_le (by positivity) (by linarith only [hloss i])
      _ = 2 * (n:ℝ) / 2^p := by simp [mul_div_assoc, mul_comm]
      _ ≤ _ := by linarith only [hp, hD]
  have hD₀ : 0 < ∑ i, w i := lt_of_lt_of_le zero_lt_one hD
  have hfull := centered_portion hw hD₀ v hw (fun _ => le_rfl) (k := 1) zero_le_one (by simp)
  have hsmall := centered_portion hw hD₀ v hb hbw (by norm_num) hbk
  calc
    _ ≤ ∑ i, ((1/90) * (w i * ‖v i - mean w v‖) + b i * ‖v i - mean w v‖) := by
      refine Finset.sum_le_sum fun i _ => ?_
      rw [← mul_assoc, ← add_mul]
      apply mul_le_mul_of_nonneg_right _ (norm_nonneg _)
      have h : w i - u i - w i / 90 ≤ b i := le_max_right _ _
      linarith
    _ ≤ _ := by
      rw [Finset.sum_add_distrib, ← Finset.mul_sum]
      linarith only [hfull, hsmall]

/-- Comparing the two means costs only the centered lost numerator divided by
the retained mass. There is no lower bound on any individual retained weight. -/
theorem perturbed_mean_bound (hw : ∀ i, 0 ≤ w i) (hD : 1 ≤ ∑ i, w i)
    (hp : 2 * (n:ℝ) / 2^p ≤ 1 / 2^23) (hu : ∀ i, 0 ≤ u i)
    (hdown : ∀ i, u i ≤ w i) (hloss : ∀ i, w i - u i ≤ w i / 90 + 2 / 2^p)
    (v : Fin n → EuclideanSpace ℝ (Fin d)) :
    ‖mean u v - mean w v‖ ≤ 1159 / 100000 * rms w v := by
  have hD₀ := zero_lt_one.trans_le hD
  have hret := total_retained hD hp hloss
  have hT := (mul_pos retainedFraction_pos hD₀).trans_le hret
  have hres : (∑ i, u i) • (mean w v - mean u v) =
      ∑ i, (w i - u i) • (v i - mean w v) := by
    simp only [sub_smul, smul_sub, Finset.sum_sub_distrib, ← Finset.sum_smul,
      ← total_smul_mean hD₀.ne' v, ← total_smul_mean hT.ne' v]
    abel
  apply le_of_mul_le_mul_left _ (mul_pos retainedFraction_pos hD₀)
  calc
    _ ≤ (∑ i, u i) * ‖mean u v - mean w v‖ := mul_le_mul_of_nonneg_right hret (norm_nonneg _)
    _ = ‖(∑ i, u i) • (mean w v - mean u v)‖ := by
      rw [norm_smul, Real.norm_of_nonneg hT.le, norm_sub_rev]
    _ ≤ ∑ i, (w i - u i) * ‖v i - mean w v‖ := by
      rw [hres]
      exact (norm_sum_le _ _).trans (Finset.sum_le_sum fun i _ => by
        rw [norm_smul, Real.norm_of_nonneg (sub_nonneg.mpr (hdown i))])
    _ ≤ _ := (lost_centered_numerator hw hD hp hu hloss v).trans (by
      unfold retainedFraction
      linarith only [mul_nonneg hD₀.le (rms_nonneg w v)])

/-- Direct FP32 rounding of the approximate mean uses its own RMS.
Domination of each numerator and retention of the denominator convert the
result to the original RMS. -/
theorem retained_rounding_budget (hw : ∀ i, 0 ≤ w i) (hD : 0 < ∑ i, w i)
    (hu : ∀ i, 0 ≤ u i) (hdown : ∀ i, u i ≤ w i)
    (hret : retainedFraction * (∑ i, w i) ≤ ∑ i, u i)
    (v : Fin n → EuclideanSpace ℝ (Fin d)) :
    kappa * rms u v ≤ 28 / 10000 * rms w v := by
  have hT := (mul_pos retainedFraction_pos hD).trans_le hret
  have hE : (∑ i, u i) * rms u v ^ 2 ≤ (∑ i, w i) * rms w v ^ 2 := by
    rw [total_mul_rms_sq hu hT.ne', total_mul_rms_sq hw hD.ne']
    exact Finset.sum_le_sum fun i _ => mul_le_mul_of_nonneg_right (hdown i) (sq_nonneg _)
  have hcomp := (mul_le_mul_of_nonneg_right hret (sq_nonneg (rms u v))).trans hE
  apply (sq_le_sq₀ (mul_nonneg kappa_nonneg (rms_nonneg _ _))
    (mul_nonneg (by norm_num) (rms_nonneg _ _))).mp
  rw [mul_pow, kappa_sq, mul_pow]
  apply le_of_mul_le_mul_left _ hD
  unfold retainedFraction at hcomp
  linarith only [hcomp, mul_nonneg hD.le (sq_nonneg (rms w v))]

end
end KVReads.Halfspace

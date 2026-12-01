module

public import KVReads.Moments.Approximation

/-! A finite exact-real attention history, its observations, and the polynomial estimator. -/

@[expose] public section

namespace KVReads.Moments

open scoped BigOperators
noncomputable section

/-- A finite nonempty set of rows. Distinct rows may have equal keys and values. -/
structure History (a b : ℝ) (E : Type*) where
  Row : Type
  finiteRow : Fintype Row
  nonemptyRow : Nonempty Row
  score : Row → Score a b
  value : Row → E

attribute [instance] History.finiteRow History.nonemptyRow

structure Observation (r : ℕ) (a b : ℝ) (E : Type*) where
  scores : Multiset (Score a b)
  scale : ℝ
  moments : Fin (r + 1) → E

variable {r : ℕ} {a b : ℝ} {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]

def History.scores (H : History a b E) : Multiset (Score a b) := Finset.univ.val.map H.score

/-- Sup norm of the finite value family. -/
def History.scale (H : History a b E) : ℝ := ‖H.value‖

omit [NormedSpace ℝ E] in
theorem History.scale_isGreatest (H : History a b E) :
    IsGreatest (Set.range fun i ↦ ‖H.value i‖) H.scale := by
  classical
  obtain ⟨i, _, hmax⟩ := Finset.univ.exists_max_image (fun j ↦ ‖H.value j‖) Finset.univ_nonempty
  have hle : H.scale ≤ ‖H.value i‖ :=
    (pi_norm_le_iff_of_nonneg (norm_nonneg _)).2 (fun j ↦ hmax j (Finset.mem_univ _))
  exact ⟨⟨i, le_antisymm (norm_le_pi_norm H.value i) hle⟩,
    fun _ ⟨j, hj⟩ ↦ hj ▸ norm_le_pi_norm H.value j⟩

def History.normalizer (H : History a b E) : ℝ := ∑ i, Real.exp (H.score i : ℝ)

def History.output (H : History a b E) : E :=
  H.normalizer⁻¹ • ∑ i, Real.exp (H.score i : ℝ) • H.value i

def History.moment (H : History a b E) (j : ℕ) : E :=
  ∑ i, (H.score i : ℝ)^j • H.value i

def History.observe (r : ℕ) (H : History a b E) : Observation r a b E :=
  ⟨H.scores, H.scale, fun j ↦ H.moment j⟩

def History.opposite (H : History a b E) : History a b E := {H with value := -H.value}

omit [NormedAddCommGroup E] [NormedSpace ℝ E] in
theorem History.normalizer_pos (H : History a b E) : 0 < H.normalizer :=
  Finset.sum_pos (fun i _ ↦ Real.exp_pos (H.score i : ℝ)) Finset.univ_nonempty

@[simp] theorem History.opposite_output (H : History a b E) : H.opposite.output = -H.output := by
  change H.normalizer⁻¹ • (∑ i : H.Row, Real.exp (H.score i : ℝ) • (-H.value i)) = -H.output
  simp only [smul_neg, Finset.sum_neg_distrib, output]

omit [NormedSpace ℝ E] in
@[simp] theorem History.opposite_scale (H : History a b E) : H.opposite.scale = H.scale := norm_neg _

theorem History.opposite_observe (H : History a b E) (hm : ∀ j : Fin (r + 1), H.moment j = 0) :
    H.opposite.observe r = H.observe r := by
  have hz (j : Fin (r + 1)) : H.opposite.moment j = H.moment j := by
    have flip : H.opposite.moment j = -H.moment j := by
      change (∑ i : H.Row, (H.score i : ℝ)^(j : ℕ) • (-H.value i)) = -H.moment j
      simp only [smul_neg, Finset.sum_neg_distrib, moment]
    rw [flip, hm j, neg_zero]
  simp only [observe, opposite_scale]
  congr 1
  exact funext hz

def normalizedLoss (A : Observation r a b E → E) (H : History a b E) : ℝ :=
  ‖A (H.observe r) - H.output‖ / H.scale

def polynomialEstimator (c : Coeff r) (o : Observation r a b E) : E :=
  ((o.scores.map (fun s : Score a b ↦ Real.exp (s : ℝ))).sum)⁻¹ • ∑ j, c j • o.moments j

omit [NormedAddCommGroup E] [NormedSpace ℝ E] in
theorem History.normalizer_from_scores (H : History a b E) :
    (H.scores.map (fun s : Score a b ↦ Real.exp (s : ℝ))).sum = H.normalizer := by
  simp only [History.scores, History.normalizer, Multiset.map_map, Function.comp_def, Finset.sum_map_val]

/-- If every score is the same, the zeroth moment and the known row count give the output. -/
theorem History.output_eq_zeroth_of_singleton (H : History a a E) :
    H.output = (Fintype.card H.Row : ℝ)⁻¹ • H.moment 0 := by
  have hs (i : H.Row) : (H.score i : ℝ) = a :=
    le_antisymm (H.score i).2.2 (H.score i).2.1
  have hZ : H.normalizer = (Fintype.card H.Row : ℝ) * Real.exp a := by
    simp [History.normalizer, hs, nsmul_eq_mul]
  have hM : H.moment 0 = ∑ i, H.value i := by simp [History.moment]
  have hcoeff : ((Fintype.card H.Row : ℝ) * Real.exp a)⁻¹ * Real.exp a =
      (Fintype.card H.Row : ℝ)⁻¹ := by
    rw [← div_eq_inv_mul, div_mul_cancel_right₀ (Real.exp_ne_zero _)]
  simp only [History.output, hZ, hs, ← Finset.smul_sum, smul_smul, hcoeff, hM]

private theorem numerator_from_moments (c : Coeff r) (H : History a b E) :
    ∑ j, c j • H.moment j = ∑ i, polyValue c (H.score i) • H.value i := by
  simp only [History.moment, Finset.smul_sum, smul_smul, polyValue, Finset.sum_smul]
  rw [Finset.sum_comm]

private theorem abs_poly_residual_le (c : Coeff r) (s : Score a b) :
    |polyValue c s - Real.exp (s : ℝ)| ≤ Real.exp (s : ℝ) * relativeError a b c := by
  calc
    _ = |Real.exp (s : ℝ) - polyValue c s| := abs_sub_comm _ _
    _ = |Real.exp (s : ℝ) * (1 - Real.exp (-(s : ℝ)) * polyValue c s)| := by
      simp [mul_sub, Real.exp_neg]
    _ = _ := by rw [abs_mul, abs_of_pos (Real.exp_pos _)]
    _ ≤ _ := mul_le_mul_of_nonneg_left (pointwise_relativeError_le c s) (Real.exp_pos _).le

/-- The estimator reads just the score multiset and the mixed moments. -/
theorem polynomialEstimator_le (c : Coeff r) (H : History a b E) (hM : 0 < H.scale) :
    normalizedLoss (polynomialEstimator c) H ≤ relativeError a b c := by
  have hZ := H.normalizer_pos
  have he : polynomialEstimator c (H.observe r) - H.output =
      H.normalizer⁻¹ • ∑ i, (polyValue c (H.score i) - Real.exp (H.score i : ℝ)) • H.value i := by
    simp only [polynomialEstimator, History.observe, History.normalizer_from_scores, numerator_from_moments,
      History.output, ← smul_sub, ← Finset.sum_sub_distrib, sub_smul]
  have hrow (i : H.Row) : ‖(polyValue c (H.score i) - Real.exp (H.score i : ℝ)) • H.value i‖ ≤
      Real.exp (H.score i : ℝ) * (relativeError a b c * H.scale) := by
    rw [norm_smul, Real.norm_eq_abs, ← mul_assoc]
    exact mul_le_mul (abs_poly_residual_le c (H.score i)) (norm_le_pi_norm H.value i)
      (norm_nonneg _) (mul_nonneg (Real.exp_pos _).le (norm_nonneg _))
  have hsum := (norm_sum_le (Finset.univ : Finset H.Row) _).trans (Finset.sum_le_sum (fun i _ ↦ hrow i))
  rw [← Finset.sum_mul] at hsum
  unfold normalizedLoss
  apply (div_le_iff₀ hM).2
  rw [he, norm_smul, Real.norm_eq_abs, abs_of_pos (inv_pos.mpr hZ)]
  calc
    _ ≤ H.normalizer⁻¹ * (H.normalizer * (relativeError a b c * H.scale)) :=
      mul_le_mul_of_nonneg_left hsum (inv_nonneg.mpr hZ.le)
    _ = _ := by rw [← mul_assoc, inv_mul_cancel₀ hZ.ne', one_mul]

end
end KVReads.Moments

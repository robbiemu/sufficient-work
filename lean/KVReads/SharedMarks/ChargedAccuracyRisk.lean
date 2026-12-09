module

public import KVReads.SharedMarks.ChargedAccuracyMoments
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-!
# Earned and terminal risk on the original tape

The early bound charges the intersection of acceptance and error.
The terminal bound splits on the estimated denominator falling below half its true mass.
-/

@[expose] public section

open MeasureTheory Set

namespace KVReads.SharedMarks.ChargedAccuracy

noncomputable section

variable {ι E : Type*} [Fintype ι] [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- The actual early acceptance inequality, including equality. -/
def earned (α β τ B : ℝ) (w u : ι → ℝ) : Prop :=
  τ * B * rowCount ι ≤ α ^ 2 * β * mass (htWeights τ w u) ^ 2

/-- Relative error of the unrounded mean from this particular mask. -/
def bad (α τ : ℝ) (w : ι → ℝ) (ref : E) (v : ι → E) (u : ι → ℝ) : Prop :=
  α * rms w ref v < ‖mean (htWeights τ w u) ref v - mean w ref v‖

private theorem noBad_of_zero {w : ι → ℝ} (hw : ∀ i, 0 < w i) (ref : E) (v : ι → E)
    (hM : rms w ref v = 0) (α τ : ℝ) (u : ι → ℝ) : ¬ bad α τ w ref v u := by
  obtain ⟨hr, hv⟩ := values_zero_of_rms_zero hw ref v hM
  unfold bad
  rw [hM]
  simp [mean, numerator, hr, hv]

private theorem event_markov {Ω : Type*} [MeasurableSpace Ω] (μ : Measure Ω)
    [IsFiniteMeasure μ] (s : Set Ω) (f : Ω → ℝ) (hint : Integrable f μ)
    (hf : ∀ u, 0 ≤ f u) {c p : ℝ} (hc : 0 < c) (hs : ∀ u ∈ s, c ≤ f u)
    (hbound : (∫ u, f u ∂μ) ≤ c * p) : μ.real s ≤ p := by
  have hsub : s ⊆ {u | c ≤ f u} := hs
  apply (mul_le_mul_iff_right₀ hc).mp
  exact ((mul_le_mul_of_nonneg_left (measureReal_mono hsub) hc.le).trans
    (mul_meas_ge_le_integral_of_nonneg (ae_of_all _ hf) hint c)).trans hbound

/-- The test and the bad answer are charged jointly, without conditioning on a paid view. -/
theorem earnedRisk {α β τ B : ℝ} (w : ι → ℝ) (ref : E) (v : ι → E)
    (hα : 0 < α) (hβ : 0 < β) (hτ : 0 < τ) (href : 1 ≤ B)
    (hw : ∀ i, 0 < w i) (hwB : ∀ i, w i ≤ B) (hBτ : B ≤ τ) :
    (tapeLaw ι).real {u | earned α β τ B w u ∧ bad α τ w ref v u} ≤ β := by
  have hw₀ (i : ι) := (hw i).le
  have hM₀ : 0 ≤ rms w ref v := Real.sqrt_nonneg _
  rcases hM₀.eq_or_lt with hM | hM
  · have hempty : {u | earned α β τ B w u ∧ bad α τ w ref v u} = ∅ :=
      eq_empty_iff_forall_notMem.mpr fun u h => noBad_of_zero hw ref v hM.symm α τ u h.2
    simp [hempty, hβ.le]
  let M := rms w ref v
  let c := τ * B * rowCount ι * M ^ 2
  have hB : 0 < B := zero_lt_one.trans_le href
  have hn : 0 < rowCount ι := rowCount_pos
  have hc : 0 < c := mul_pos (mul_pos (mul_pos hτ hB) hn) (sq_pos_of_pos hM)
  refine event_markov _ _ (fun u => β * ‖residual τ w ref v u‖ ^ 2)
    ((residual_sq_integrable hw₀ ref v τ).const_mul _) (fun u => mul_nonneg hβ.le (sq_nonneg _))
    hc ?_ ?_
  · rintro u ⟨hg, he⟩
    let d := mass (htWeights τ w u)
    let e := ‖mean (htWeights τ w u) ref v - mean w ref v‖
    have hd := (mass_pos (htWeights_nonneg hτ.le w u)).le
    have hs : (α * M) ^ 2 ≤ e ^ 2 :=
      (sq_le_sq₀ (mul_nonneg hα.le hM.le) (norm_nonneg _)).2 he.le
    rw [residual_eq_mass_smul_error hτ.le, norm_smul, Real.norm_eq_abs, abs_of_nonneg hd]
    change c ≤ β * (d * e) ^ 2
    calc
      c ≤ α ^ 2 * β * d ^ 2 * M ^ 2 := mul_le_mul_of_nonneg_right hg (sq_nonneg _)
      _ = β * d ^ 2 * (α * M) ^ 2 := by ring
      _ ≤ β * d ^ 2 * e ^ 2 := mul_le_mul_of_nonneg_left hs (mul_nonneg hβ.le (sq_nonneg _))
      _ = _ := by ring
  · rw [integral_const_mul]
    have h := (centeredMoments w ref v hτ hw₀ (fun i => (hwB i).trans hBτ)).1
    have hD := mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left (mass_upper href hwB) hτ.le)
      (sq_nonneg M)
    calc
      _ ≤ β * (τ * mass w * M ^ 2) := mul_le_mul_of_nonneg_left h hβ.le
      _ ≤ β * (τ * (B * rowCount ι) * M ^ 2) := mul_le_mul_of_nonneg_left hD hβ.le
      _ = _ := by dsimp only [c]; ring

/-- At a preplanned level, unconditional risk accounts for both a denominator undershoot
and a large centered numerator. -/
theorem terminalRisk {α τ : ℝ} (w : ι → ℝ) (ref : E) (v : ι → E)
    (hα : 0 < α) (hτ : 0 < τ) (hw : ∀ i, 0 < w i) (hwτ : ∀ i, w i ≤ τ) :
    (tapeLaw ι).real {u | bad α τ w ref v u} ≤
      4 * τ / mass w * (1 + (α ^ 2)⁻¹) := by
  let D := mass w
  let M := rms w ref v
  let d (u : ι → ℝ) := mass (htWeights τ w u)
  let Y := residual τ w ref v
  have hw₀ (i : ι) := (hw i).le
  have hD : 0 < D := mass_pos hw₀
  have hM₀ : 0 ≤ M := Real.sqrt_nonneg _
  rcases hM₀.eq_or_lt with hM | hM
  · have hempty : {u | bad α τ w ref v u} = ∅ :=
      eq_empty_iff_forall_notMem.mpr fun u => noBad_of_zero hw ref v hM.symm α τ u
    rw [hempty, measureReal_empty]
    positivity
  obtain ⟨hy, hd⟩ := centeredMoments w ref v hτ hw₀ hwτ
  let low := {u | d u < D / 2}
  let large := {u | (α * M * D / 2) ^ 2 ≤ ‖Y u‖ ^ 2}
  have hlow : (tapeLaw ι).real low ≤ 4 * τ / D := by
    refine event_markov _ _ (fun u => (d u - D) ^ 2) (massError_sq_integrable τ w)
      (fun _ => sq_nonneg _) (c := (D / 2) ^ 2) (by positivity) ?_ ?_
    · intro u hu
      change d u < D / 2 at hu
      calc
        (D / 2) ^ 2 ≤ (D - d u) ^ 2 :=
          (sq_le_sq₀ (by positivity) (by linarith)).2 (by linarith)
        _ = _ := by ring
    · refine hd.trans_eq ?_
      change τ * D = _
      field_simp
      ring
  have hlarge : (tapeLaw ι).real large ≤ 4 * τ / D / α ^ 2 := by
    refine event_markov _ _ (fun u => ‖Y u‖ ^ 2) (residual_sq_integrable hw₀ ref v τ)
      (fun _ => sq_nonneg _) (c := (α * M * D / 2) ^ 2) (by positivity) (fun _ h => h) ?_
    refine hy.trans_eq ?_
    change τ * D * M ^ 2 = _
    field_simp
    ring
  have hcover : {u | bad α τ w ref v u} ⊆ low ∪ large := by
    intro u he
    by_cases h : d u < D / 2
    · exact Or.inl h
    · apply Or.inr
      change (α * M * D / 2) ^ 2 ≤ ‖residual τ w ref v u‖ ^ 2
      have hdpos : 0 < d u := mass_pos (htWeights_nonneg hτ.le w u)
      rw [residual_eq_mass_smul_error hτ.le, norm_smul, Real.norm_eq_abs, abs_of_pos hdpos]
      apply (sq_le_sq₀ (by positivity) (mul_nonneg hdpos.le (norm_nonneg _))).2
      calc
        α * M * D / 2 = D / 2 * (α * M) := by ring
        _ ≤ d u * ‖mean (htWeights τ w u) ref v - mean w ref v‖ :=
          mul_le_mul (le_of_not_gt h) he.le (mul_nonneg hα.le hM.le) hdpos.le
  calc
    _ ≤ (tapeLaw ι).real (low ∪ large) := measureReal_mono hcover
    _ ≤ (tapeLaw ι).real low + (tapeLaw ι).real large := measureReal_union_le _ _
    _ ≤ 4 * τ / D + 4 * τ / D / α ^ 2 := add_le_add hlow hlarge
    _ = _ := by change _ = 4 * τ / D * (1 + (α ^ 2)⁻¹); ring

end
end KVReads.SharedMarks.ChargedAccuracy

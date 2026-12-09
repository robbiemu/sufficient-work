module

public import KVReads.SharedMarks.ChargedEntryCount
public import KVReads.SharedMarks.ChargedExecutionBudget
public import KVReads.SharedMarks.ChargedGapAgreement

/-! Production work is bounded by the sum of the stage charges, fixed
addressed bookkeeping, and a full pass only on the dense branch. -/

@[expose] public section

open MeasureTheory Set
open scoped ENNReal

namespace KVReads.SharedMarks.ChargedSeedCall

open ChargedAccuracy ChargedBF16Call ChargedReader ChargedGrid
open ChargedWorkMeasure ChargedGapLaw ChargedRefinement

noncomputable section

variable {H κ : Type*} [Fintype H] [DecidableEq H] {n d : ℕ}

def stageBase (n k width : ℕ) : ℝ := 7 * addressWidth n + k + 21 + width

def denseBudget (input : Data H κ n d) (p : Parameters H) (k : ℕ)
    (perRow : ℝ≥0∞) (z : Seeds p n k) : ℝ≥0∞ :=
  (denseUsed p input.value input.weight k).indicator
    (fun _ => ((n + 1 : ℕ) : ℝ≥0∞) * perRow) (assembled p n k z)

def bitBudget (input : Data H κ n d) (p : Parameters H) (k width : ℕ)
    (base perRow markScale : ℝ≥0∞) (z : Seeds p n k) : ℝ≥0∞ :=
  if n + 1 < target p k then base + ((n+1 : ℕ) : ℝ≥0∞)*perRow
  else base + 644 * gapBudget p n k (stageBase (n+1) k 0) 4 z +
    markScale * markBudget input p k (stageBase (n+1) k width) 5 z + denseBudget input p k perRow z

omit [DecidableEq H] in
theorem gapBudget_measurable (p : Parameters H) (n k : ℕ) (a : ℝ) (degree : ℕ) :
    Measurable (gapBudget p n k a degree) := by
  unfold gapBudget
  apply Finset.measurable_sum
  intro j _
  apply Finset.measurable_sum
  intro i _
  exact (stageBudget_measurable _ (gapAmbiguity_measurable _ _) _ _).comp
    (evalGap_preserving p n k j _).measurable

omit [DecidableEq H] in
theorem markBudget_measurable (input : Data H κ n d) (p : Parameters H) (k : ℕ)
    (a : ℝ) (degree : ℕ) : Measurable (markBudget input p k a degree) := by
  unfold markBudget
  apply Finset.measurable_sum
  intro j _
  apply Finset.measurable_sum
  intro i _
  exact ((measurable_const.indicator (entered_measurable p k j i)).comp measurable_fst).mul
    ((stageBudget_measurable _ (markAmbiguity_measurable _ _ _ _ _ _ _ _) _ _).comp
      ((evalLocal_preserving p n k (cutoffIndex p n k j).castSucc i).measurable.comp measurable_snd))

theorem expected_denseBudget (input : Data H κ n d) (p : Parameters H) (k : ℕ)
    (perRow : ℝ≥0∞) (hK : 0 < target p k) (hn : target p k ≤ n + 1) :
    ∫⁻ z, denseBudget input p k perRow z ∂seedMeasure p n k ≤ perRow := by
  have he := assembled_preserving p n k
  have hm : Measurable ((denseUsed p input.value input.weight k).indicator
    (fun _ => ((n+1 : ℕ) : ℝ≥0∞) * perRow)) :=
    measurable_const.indicator (denseUsed_measurable _ _ _ _)
  unfold denseBudget
  rw [← lintegral_map hm he.measurable, he.map_eq]
  exact expected_denseCharge _ _ _ k hK hn perRow

def feeBound (base coeff : ℝ) (degree : ℕ) : ℝ≥0∞ :=
  ENNReal.ofReal (base^degree) + ENNReal.ofReal (base^degree * coeff * ChargedBits.geometricMoment degree)

theorem expected_bitBudget_sparse (input : Data H κ n d) (p : Parameters H) (k width : ℕ)
    (base perRow markScale : ℝ≥0∞) (hK : 0 < target p k) (hn : target p k ≤ n+1)
    (hd : 0 < d) (hB : ∀ h, 1 ≤ p.upper h) :
    ∫⁻ z, bitBudget input p k width base perRow markScale z ∂seedMeasure p n k ≤
      base + (644 * (((k+1 : ℕ) : ℝ≥0∞) * slotCount p n k *
        feeBound (stageBase (n+1) k 0) (1/4) 4)) +
      markScale * (ENNReal.ofReal (2*target p k) *
        feeBound (stageBase (n+1) k width) (4 * Fintype.card H * (k+1)) 5) + perRow := by
  let a := stageBase (n+1) k 0
  let b := stageBase (n+1) k width
  have hkn : (0:ℝ) ≤ k := by positivity
  have hwn : (0:ℝ) ≤ width := by positivity
  have hln : (0:ℝ) ≤ addressWidth (n+1) := by positivity
  have ha : 1 ≤ a := by
    unfold a stageBase
    linarith only [hkn, hln]
  have hb : 1 ≤ b := by
    unfold b stageBase
    linarith only [hkn, hwn, hln]
  have he := entryMass_bound p k hK hn (almostSure_gapAgrees n _ (valid_cutoffs p n k))
  have hm := (expected_markBudget_paid input p k hd hB hb 5 (entered_measurable p k)).trans
    (mul_le_mul_left he (feeBound b (4 * Fintype.card H * (k+1)) 5))
  have hg := expected_gapBudget p n k ha 4
  have hgMeas := gapBudget_measurable p n k a 4
  have hmMeas := markBudget_measurable input p k b 5
  let : IsProbabilityMeasure (seedMeasure p n k) := inferInstance
  unfold bitBudget
  simp only [ite_eq_right (Nat.not_lt.mpr hn)]
  let g (z : Seeds p n k) := (644 : ℝ≥0∞) * gapBudget p n k a 4 z
  let m (z : Seeds p n k) := markScale * markBudget input p k b 5 z
  have hgM : Measurable g := measurable_const.mul hgMeas
  have hmM : Measurable m := measurable_const.mul hmMeas
  have hgBound : ∫⁻ z, g z ∂seedMeasure p n k ≤
      644 * (((k+1 : ℕ) : ℝ≥0∞) * slotCount p n k * feeBound a (1/4) 4) := by
    unfold g
    rw [lintegral_const_mul _ hgMeas]
    exact mul_le_mul_right hg _
  have hmBound : ∫⁻ z, m z ∂seedMeasure p n k ≤
      markScale * (ENNReal.ofReal (2*target p k) * feeBound b (4 * Fintype.card H * (k+1)) 5) := by
    unfold m
    rw [lintegral_const_mul _ hmMeas]
    exact mul_le_mul_right hm _
  have hbBound : ∫⁻ _ : Seeds p n k, base ∂seedMeasure p n k ≤ base := by simp
  exact expected_sum _ ((measurable_const.add hgM).add hmM)
    (expected_sum _ (measurable_const.add hgM) (expected_sum _ measurable_const hbBound hgBound) hmBound)
    (expected_denseBudget input p k perRow hK hn)

theorem expected_bitBudget_dense (input : Data H κ n d) (p : Parameters H) (k width : ℕ)
    (base perRow markScale : ℝ≥0∞) (hn : n + 1 < target p k) :
    ∫⁻ z, bitBudget input p k width base perRow markScale z ∂seedMeasure p n k ≤
      base + (target p k : ℝ≥0∞) * perRow := by
  let : IsProbabilityMeasure (seedMeasure p n k) := inferInstance
  simp only [bitBudget, ite_eq_left hn, lintegral_const, measure_univ, mul_one]
  exact add_le_add le_rfl (mul_le_mul_left (Nat.cast_le.mpr hn.le) _)

end
end KVReads.SharedMarks.ChargedSeedCall

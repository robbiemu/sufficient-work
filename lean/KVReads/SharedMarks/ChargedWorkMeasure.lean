module

public import KVReads.SharedMarks.ChargedRefinement
public import KVReads.SharedMarks.ChargedReaderCost
public import Mathlib.MeasureTheory.Measure.Prod

/-!
# Expected refinement charges

A first-stage charge pays the starting prefix and computation. Only reached
retry stages charge further work. A mark's prospective charge is multiplied
by the event that the addressed discovery selects its row in that band.
-/

@[expose] public section

open MeasureTheory Set
open scoped ENNReal

namespace KVReads.SharedMarks.ChargedWorkMeasure

open ChargedBits ChargedRefinement ChargedLevelArithmetic

noncomputable section

def stageBudget (E : ℕ → Set ℝ) (a : ℝ) (d : ℕ) (w : ℝ) : ℝ≥0∞ :=
  ENNReal.ofReal (a^d) + retryWork E (fun r => ENNReal.ofReal ((a+r)^d)) w

theorem stageBudget_measurable (E : ℕ → Set ℝ) (hm : ∀ r, MeasurableSet (E r))
    (a : ℝ) (d : ℕ) : Measurable (stageBudget E a d) := by
  have hf : Measurable (retryWork E (fun r => ENNReal.ofReal ((a+r)^d))) :=
    Measurable.tsum fun r => measurable_const.indicator <|
      MeasurableSet.iInter fun i : Fin (r+1) => hm i.val
  exact measurable_const.add hf

theorem expected_stageBudget (E : ℕ → Set ℝ) (hm : ∀ r, MeasurableSet (E r))
    {C a : ℝ} (hC : 0 ≤ C) (ha : 1 ≤ a) (d : ℕ)
    (hprob : ∀ r, intervalLaw 0 1 (E r) ≤ ENNReal.ofReal (C * (1/2:ℝ)^r)) :
    ∫⁻ w, stageBudget E a d w ∂intervalLaw 0 1 ≤
      ENNReal.ofReal (a^d) + ENNReal.ofReal (a^d * C * geometricMoment d) := by
  have : IsProbabilityMeasure (intervalLaw 0 1) := intervalLaw_isProbability (by norm_num)
  unfold stageBudget
  rw [lintegral_add_left measurable_const, lintegral_const, measure_univ, mul_one]
  exact add_le_add le_rfl (expected_polynomial_retry (intervalLaw 0 1) E hm hC ha hprob d)

theorem expected_uniform_gapBudget {q : ℚ} (h₀ : 0 ≤ q) (h₁ : q ≤ 1)
    (n : ℕ) {a : ℝ} (ha : 1 ≤ a) (d : ℕ) :
    ∫⁻ w, stageBudget (gapAmbiguity q n) a d w ∂intervalLaw 0 1 ≤
      ENNReal.ofReal (a^d) + ENNReal.ofReal (a^d * (1/4) * geometricMoment d) := by
  apply expected_stageBudget (gapAmbiguity q n) (gapAmbiguity_measurable q n) (by norm_num) ha d
  intro r
  simpa only [gapAmbiguity, one_div, mul_inv, inv_pow] using gap_uniform_tail h₀ h₁ n r

def markAmbiguity {H : Type*} (cs : H → ChargedExp.Dyadic) (B : H → ℚ)
    (d C n K k : ℕ) (birth : Fin (k + 1)) (b : ℕ) : Set ℝ :=
  {w | ∃ h j, markStage (cs h) d C n K k birth j (B h) b (prefixWord b w) = none}

theorem markAmbiguity_measurable {H : Type*} (cs : H → ChargedExp.Dyadic) (B : H → ℚ)
    (d C n K k : ℕ) (birth : Fin (k + 1)) (b : ℕ) :
    MeasurableSet (markAmbiguity cs B d C n K k birth b) :=
  measurable_prefix_event b fun code => ∃ h j, markStage (cs h) d C n K k birth j (B h) b code = none

theorem expected_markBudget {H : Type*} [Fintype H] (cs : H → ChargedExp.Dyadic) (B : H → ℚ)
    (d C n K k : ℕ) (birth : Fin (k + 1)) (hd : 0 < d)
    (hC : ∀ h, |ChargedExp.score (cs h) d| + 1 ≤ C) (hB : ∀ h, 1 ≤ B h)
    {a : ℝ} (ha : 1 ≤ a) (degree : ℕ) :
    ∫⁻ w, stageBudget (markAmbiguity cs B d C n K k birth) a degree w ∂intervalLaw 0 1 ≤
      ENNReal.ofReal (a^degree) +
        ENNReal.ofReal (a^degree * (4 * Fintype.card H * (k+1)) * geometricMoment degree) := by
  refine expected_stageBudget _ (markAmbiguity_measurable cs B d C n K k birth)
    (by positivity) ha degree fun r => ?_
  simpa only [markAmbiguity, div_eq_mul_inv, one_mul, inv_pow] using
    mark_stage_family_tail cs B d C n K k birth r hd hC hB

/-- The fresh local word is independent of discovery. Consequently charging
its algorithm only after a hit multiplies its work by the entry probability. -/
theorem independent_pay {Ω X : Type*} [MeasurableSpace Ω] [MeasurableSpace X]
    (μ : Measure Ω) (ν : Measure X) [SFinite ν] {entered : Set Ω} (he : MeasurableSet entered)
    (charge : X → ℝ≥0∞) (hc : Measurable charge) :
    ∫⁻ z : Ω × X, entered.indicator (fun _ => 1) z.1 * charge z.2 ∂μ.prod ν =
      μ entered * ∫⁻ x, charge x ∂ν := by
  let gate : Ω → ℝ≥0∞ := entered.indicator (fun _ => 1)
  have hg : Measurable gate := measurable_const.indicator he
  have hm : Measurable (fun z : Ω × X => gate z.1 * charge z.2) :=
    (hg.comp measurable_fst).mul (hc.comp measurable_snd)
  change (∫⁻ z, gate z.1 * charge z.2 ∂μ.prod ν) = _
  rw [lintegral_prod _ hm.aemeasurable]
  simp_rw [lintegral_const_mul _ hc]
  rw [lintegral_mul_const _ hg]
  unfold gate
  rw [lintegral_indicator_const he, one_mul]

/-- A finite list of charged slots needs only a common marginal bound: the
proof does not require the per-slot charges to be independent. -/
theorem sum_charges {Ω ι : Type*} [MeasurableSpace Ω] [Fintype ι] (μ : Measure Ω)
    (charge : ι → Ω → ℝ≥0∞) (hmeas : ∀ i, Measurable (charge i))
    (budget : ι → ℝ≥0∞) (h : ∀ i, ∫⁻ u, charge i u ∂μ ≤ budget i) :
    ∫⁻ u, ∑ i, charge i u ∂μ ≤ ∑ i, budget i := by
  rw [lintegral_finsetSum _ (fun i _ => hmeas i)]
  exact Finset.sum_le_sum fun i _ => h i

end
end KVReads.SharedMarks.ChargedWorkMeasure

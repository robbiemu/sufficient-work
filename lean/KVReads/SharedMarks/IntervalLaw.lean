module

public import Mathlib.MeasureTheory.Measure.Lebesgue.Basic
public import Mathlib.Probability.ConditionalProbability

/-!
# Real uniform marks on residual intervals

The conditioning event of a fixed reveal pattern is a rectangle on the unseen
coordinates. Its exact probability is a product of interval-length ratios.
As measures on the whole residual tape, conditioning on that rectangle gives
the product of the normalized Lebesgue measures of its selected intervals.
-/

@[expose] public section

open MeasureTheory ProbabilityTheory Set
open scoped ENNReal

namespace KVReads.SharedMarks

/-- Normalized Lebesgue measure on a right-closed interval. An empty interval has zero measure. -/
noncomputable abbrev intervalLaw (a b : ℝ) : Measure ℝ :=
  ProbabilityTheory.cond volume (Ioc a b)

theorem intervalLaw_isProbability {a b : ℝ} (h : a < b) : IsProbabilityMeasure (intervalLaw a b) :=
  cond_isProbabilityMeasure_of_finite (by simp [Real.volume_Ioc, h]) (by simp [Real.volume_Ioc])

/-- A subinterval's conditional probability is its length divided by the old positive length. -/
theorem intervalLaw_subinterval {s t a b : ℝ} (hst : s < t) (hsa : s ≤ a) (hbt : b ≤ t) :
    intervalLaw s t (Ioc a b) = ENNReal.ofReal ((b - a) / (t - s)) := by
  rw [intervalLaw, cond_apply measurableSet_Ioc, inter_eq_right.mpr (Ioc_subset_Ioc hsa hbt),
    Real.volume_Ioc, Real.volume_Ioc, ENNReal.ofReal_div_of_pos (sub_pos.mpr hst),
    ENNReal.div_eq_inv_mul]

/-- Further restricting a residual interval gives the normalized Lebesgue law on the smaller one. -/
theorem intervalLaw_cond_subinterval {s t a b : ℝ} (hsa : s ≤ a) (hbt : b ≤ t) :
    ProbabilityTheory.cond (intervalLaw s t) (Ioc a b) = intervalLaw a b := by
  rw [intervalLaw, cond_cond_eq_cond_inter' measurableSet_Ioc measurableSet_Ioc
    (by simp [Real.volume_Ioc]), inter_eq_right.mpr (Ioc_subset_Ioc hsa hbt)]

/-- Weighting an interval law by its length recovers unnormalized Lebesgue restriction. -/
theorem intervalLaw_weighted (a b : ℝ) :
    ENNReal.ofReal (b - a) • intervalLaw a b = volume.restrict (Ioc a b) := by
  ext E hE
  rw [smul_apply, smul_eq_mul, mul_comm, Measure.restrict_apply hE, inter_comm,
    ← Real.volume_Ioc]
  exact cond_mul_eq_inter' measurableSet_Ioc (by simp [Real.volume_Ioc]) E

/-- Selecting a band with its length-ratio probability, then drawing its conditional mark,
recovers the original measure. A band of zero length has zero weight. -/
theorem intervalLaw_split {s t b : ℝ} (hsb : s < b) (hst : s ≤ t) (htb : t ≤ b) :
    intervalLaw s b =
      ENNReal.ofReal ((t - s) / (b - s)) • intervalLaw s t +
      ENNReal.ofReal ((b - t) / (b - s)) • intervalLaw t b := by
  rw [ENNReal.ofReal_div_of_pos (sub_pos.mpr hsb), ENNReal.ofReal_div_of_pos (sub_pos.mpr hsb),
    ENNReal.div_eq_inv_mul, ENNReal.div_eq_inv_mul, ← smul_smul, ← smul_smul,
    intervalLaw_weighted, intervalLaw_weighted, ← smul_add,
    ← Measure.restrict_union (Ioc_disjoint_Ioc_of_le (le_refl t)) measurableSet_Ioc,
    Ioc_union_Ioc_eq_Ioc hst htb, intervalLaw, ProbabilityTheory.cond, Real.volume_Ioc]

/-- The affine mark `a + (b-a)U` generated from a fresh unit uniform has the prescribed band law. -/
theorem intervalLaw_affine {a b : ℝ} (hab : a < b) :
    Measure.map (fun x : ℝ => a + (b - a) * x) (intervalLaw 0 1) = intervalLaw a b := by
  have hk : 0 < b - a := sub_pos.mpr hab
  have hpre : (fun x : ℝ => a + (b - a) * x) ⁻¹' Ioc a b = Ioc 0 1 := by
    ext x
    change (a < a + (b - a) * x ∧ a + (b - a) * x ≤ b) ↔ 0 < x ∧ x ≤ 1
    have hup : a + (b - a) * x ≤ b ↔ (b - a) * x ≤ (b - a) * 1 := by
      rw [mul_one]
      constructor <;> intro h <;> linarith
    rw [hup, lt_add_iff_pos_right, mul_pos_iff_of_pos_left hk, mul_le_mul_iff_right₀ hk]
  have hmap : Measure.map (fun x : ℝ => a + (b - a) * x) volume =
      (ENNReal.ofReal (b - a))⁻¹ • volume := by
    change Measure.map ((a + ·) ∘ ((b - a) * ·)) volume = _
    rw [← Measure.map_map (measurable_const_add _) (measurable_const_mul _),
      Real.map_volume_mul_left hk.ne', Measure.map_smul _ (measurable_const_add a).aemeasurable,
      map_add_left_eq_self,
      abs_of_pos (inv_pos.mpr hk), ENNReal.ofReal_inv_of_pos hk]
  have hunit : intervalLaw 0 1 = volume.restrict (Ioc (0 : ℝ) 1) := by
    simp [intervalLaw, ProbabilityTheory.cond, Real.volume_Ioc]
  rw [hunit, ← hpre, ← Measure.restrict_map (by fun_prop) measurableSet_Ioc, hmap,
    Measure.restrict_smul, intervalLaw, ProbabilityTheory.cond, Real.volume_Ioc]

/-- Conditioning a product of finite measures on a measurable rectangle factors joint measures.
A zero-measure rectangle gives a zero measure on both sides. -/
theorem cond_pi_rectangle {ι : Type*} [Fintype ι] {α : ι → Type*} [∀ i, MeasurableSpace (α i)]
    (μ : (i : ι) → Measure (α i)) [∀ i, IsFiniteMeasure (μ i)]
    (A : (i : ι) → Set (α i)) (hA : ∀ i, MeasurableSet (A i)) :
    ProbabilityTheory.cond (Measure.pi μ) (univ.pi A) =
      Measure.pi (fun i => ProbabilityTheory.cond (μ i) (A i)) := by
  symm
  apply Measure.pi_eq
  intro E _
  rw [cond_apply (MeasurableSet.univ_pi hA), ← Set.pi_inter_distrib, Measure.pi_pi, Measure.pi_pi]
  simp only [cond_apply (hA _), ← ENNReal.div_eq_inv_mul]
  exact (ENNReal.prod_div_distrib_of_ne_top (fun i _ => measure_ne_top (μ i) (A i))).symm

/-- Both the probability of a residual box and the law of the full tape beyond that observation.
Each row can independently select the lower or upper subinterval at its next cutoff. -/
theorem idealRectangleLaw {ι : Type*} [Fintype ι] (s t a b : ι → ℝ) (hst : ∀ i, s i < t i)
    (hsa : ∀ i, s i ≤ a i) (hbt : ∀ i, b i ≤ t i) :
    Measure.pi (fun i => intervalLaw (s i) (t i)) (univ.pi fun i => Ioc (a i) (b i)) =
      ∏ i, ENNReal.ofReal ((b i - a i) / (t i - s i)) ∧
    ProbabilityTheory.cond (Measure.pi (fun i => intervalLaw (s i) (t i)))
      (univ.pi fun i => Ioc (a i) (b i)) = Measure.pi (fun i => intervalLaw (a i) (b i)) := by
  constructor
  · rw [Measure.pi_pi]
    exact Finset.prod_congr rfl fun i _ => intervalLaw_subinterval (hst i) (hsa i) (hbt i)
  · rw [cond_pi_rectangle _ _ fun _ => measurableSet_Ioc]
    congr 1
    funext i
    exact intervalLaw_cond_subinterval (hsa i) (hbt i)

/-- A complete real tape after an observation has point masses at fixed paid words and
independent interval laws at the unseen rows. -/
noncomputable def realRowLaw (s : ℝ) (seen : Option ℝ) : Measure ℝ :=
  match seen with
  | some x => Measure.dirac x
  | none => intervalLaw s 1

/-- The lazy real update keeps each paid word and splits only unseen intervals. -/
noncomputable def raisedRowLaw (s t : ℝ) (seen : Option ℝ) : Measure ℝ :=
  match seen with
  | some x => Measure.dirac x
  | none =>
    ENNReal.ofReal ((t - s) / (1 - s)) • intervalLaw s t +
    ENNReal.ofReal ((1 - t) / (1 - s)) • intervalLaw t 1

/-- Independent conditional band draws give exactly the original joint completion measure.
The cutoffs may be functions of the fixed input view to this update. -/
theorem idealRaiseCompletesTape {ι : Type*} [Fintype ι] (s t : ι → ℝ) (seen : ι → Option ℝ)
    (hunseen : ∀ i, seen i = none → s i < 1) (hst : ∀ i, s i ≤ t i) (ht : ∀ i, t i ≤ 1) :
    Measure.pi (fun i => raisedRowLaw (s i) (t i) (seen i)) =
      Measure.pi (fun i => realRowLaw (s i) (seen i)) := by
  congr 1
  funext i
  cases h : seen i with
  | some x => rfl
  | none => exact (intervalLaw_split (hunseen i h) (hst i) (ht i)).symm

end KVReads.SharedMarks

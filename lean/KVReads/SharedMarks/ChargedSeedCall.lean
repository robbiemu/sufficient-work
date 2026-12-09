module

public import KVReads.SharedMarks.ChargedBF16Call
public import KVReads.SharedMarks.ChargedGapSource
public import KVReads.SharedMarks.ChargedWorkMeasure

/-!
# The fixed call on independent addressed seeds

A complete tape is a deterministic proof object assembled from the same
independent gap and local seeds. Error and original-row bounds therefore
transfer to those seeds without a change of controller, cutoff, or word.
-/

@[expose] public section

open MeasureTheory Set
open scoped ENNReal

namespace KVReads.SharedMarks.ChargedSeedCall

open ChargedAccuracy ChargedBF16Call ChargedReader ChargedGapLaw

noncomputable section

variable {H κ : Type*} [Fintype H] {n d : ℕ}

def cutoffs (p : Parameters H) (n k : ℕ) : List ℝ :=
  (List.finRange (k + 1)).map (levelCut p n k)

@[simp] theorem cutoffs_length (p : Parameters H) (n k : ℕ) : (cutoffs p n k).length = k + 1 := by
  simp [cutoffs]

def cutoffIndex (p : Parameters H) (n k : ℕ) (j : Fin (k+1)) :
    Fin (cutoffs p n k).length :=
  j.cast (cutoffs_length p n k).symm

theorem cutoffs_at (p : Parameters H) (n k : ℕ) (j : Fin (k+1)) :
    (cutoffs p n k)[cutoffIndex p n k j] = levelCut p n k j := by
  simp [cutoffIndex, cutoffs]
  congr 1

theorem valid_cutoffs (p : Parameters H) (n k : ℕ) : ChargedBandLaw.Valid 0 (cutoffs p n k) := by
  have hvalid (xs : List ℝ) (s : ℝ) (hs : ∀ x ∈ xs, s ≤ x)
      (hu : ∀ x ∈ xs, x ≤ 1) (hsort : xs.Pairwise (· ≤ ·)) : ChargedBandLaw.Valid s xs := by
    induction xs generalizing s with
    | nil => trivial
    | cons x xs ih =>
      refine ⟨hs x (by simp), hu x (by simp), ih x ?_ ?_ (List.pairwise_cons.mp hsort).2⟩
      · exact (List.pairwise_cons.mp hsort).1
      · intro y hy
        exact hu y (by simp [hy])
  refine hvalid _ 0 ?_ ?_ ?_
  · intro x hx
    obtain ⟨j, _, rfl⟩ := List.mem_map.mp hx
    exact (dyadicCutoff_valid _ _ _ j).1.le
  · intro x hx
    obtain ⟨j, _, rfl⟩ := List.mem_map.mp hx
    exact (dyadicCutoff_valid _ _ _ j).2
  · unfold cutoffs
    rw [List.pairwise_map, List.pairwise_iff_getElem]
    intro i j _ _ hij
    apply levelCut_mono
    simpa only [List.getElem_finRange, Fin.le_def, Fin.val_cast] using hij.le

abbrev Seeds (p : Parameters H) (n k : ℕ) :=
  GapSeeds n (cutoffs p n k) × LocalSeeds n (cutoffs p n k)

abbrev seedMeasure (p : Parameters H) (n k : ℕ) : Measure (Seeds p n k) :=
  (gapSeedsLaw n (cutoffs p n k)).prod (localSeedsLaw n (cutoffs p n k))

def assembled (p : Parameters H) (n k : ℕ) (seeds : Seeds p n k) : Fin n → ℝ :=
  rawMarks 0 (cutoffs p n k) (RelEmbedding.refl (α := Fin n) (· ≤ ·)) seeds.1 seeds.2

theorem assembled_preserving (p : Parameters H) (n k : ℕ) :
    MeasurePreserving (assembled p n k) (seedMeasure p n k) (tapeLaw (Fin n)) :=
  ⟨(rawMarks_preserving 0 _ _ zero_le_one (valid_cutoffs p n k)).measurable,
    rawMarks_tapeLaw _ _ (valid_cutoffs p n k)⟩

theorem evalGap_preserving (p : Parameters H) (n k : ℕ) (j : Fin (k + 1)) (i : Fin (n + 1)) :
    MeasurePreserving (fun z : Seeds p n k => z.1 (cutoffIndex p n k j) i)
      (seedMeasure p n k) (intervalLaw 0 1) := by
  let ts := cutoffs p n k
  exact (measurePreserving_eval (fun _ : Fin (n + 1) => intervalLaw 0 1) i).comp
    ((measurePreserving_eval (fun _ : Fin ts.length => ChargedGapLaw.rows (n + 1) (intervalLaw 0 1))
      (cutoffIndex p n k j)).comp measurePreserving_fst)

theorem evalLocal_preserving (p : Parameters H) (n k : ℕ)
    (j : Fin ((cutoffs p n k).length+1)) (i : Fin n) :
    MeasurePreserving (fun z : LocalSeeds n (cutoffs p n k) => z j i)
      (localSeedsLaw n (cutoffs p n k)) (intervalLaw 0 1) :=
  (measurePreserving_eval (fun _ : Fin n => intervalLaw 0 1) i).comp
    (measurePreserving_eval _ j)

variable [DecidableEq H]

/-- This is a pushforward of a measurable event on the actual funded trace. -/
theorem fresh_output_risk [Nonempty H] [Fintype κ] (input : Data H κ n d) (δ₀ : ℚ) (k : ℕ)
    (hd : 0 < d) (hvalid : input.headerValid) (hδ : 0 < (δ₀ : ℝ)) :
    let p := input.prepare δ₀
    (seedMeasure p n k).real {z | ∃ h word, input.runOutput δ₀ k (assembled p n k z) h = some word ∧
      ¬ wordAccurate input.weight input.value h word} ≤ δ₀ := by
  let p := input.prepare δ₀
  let fail := inaccurate p input.value input.weight input.denseApprox k
  have hp := assembled_preserving p n k
  have he : MeasurableSet fail := measurableSet_inaccurate _ _ _ _ _
  change (seedMeasure p n k).real (assembled p n k ⁻¹' fail) ≤ _
  rw [← map_measureReal_apply hp.measurable he, hp.map_eq]
  exact (fixed_call_outputs input δ₀ k hd hvalid hδ).2

/-- A ceiling on the funded-band slot is safe: within any band a request's
rank is at most the original pool size and at most the original cap. -/
def slotCount (p : Parameters H) (n k : ℕ) : ℕ :=
  min (n + 1) (ChargedGrid.addressCap (n+1) (target p k) + 1)

def gapBudget (p : Parameters H) (n k : ℕ) (a : ℝ) (degree : ℕ) (z : Seeds p n k) : ℝ≥0∞ :=
  ∑ j : Fin (k + 1), ∑ i : Fin (slotCount p n k),
    ChargedWorkMeasure.stageBudget
      (ChargedRefinement.gapAmbiguity (ChargedLevelArithmetic.survival (n+1) (target p k) k j) (n+1))
      a degree (z.1 (cutoffIndex p n k j) (i.castLE (Nat.min_le_left _ _)))

omit [DecidableEq H] in
theorem expected_gapBudget (p : Parameters H) (n k : ℕ) {a : ℝ} (ha : 1 ≤ a) (degree : ℕ) :
    ∫⁻ z, gapBudget p n k a degree z ∂seedMeasure p n k ≤
      ((k + 1 : ℕ) : ℝ≥0∞) * (slotCount p n k : ℝ≥0∞) *
        (ENNReal.ofReal (a^degree) +
          ENNReal.ofReal (a^degree * (1/4) * ChargedBits.geometricMoment degree)) := by
  let fee := ENNReal.ofReal (a^degree) +
    ENNReal.ofReal (a^degree * (1/4) * ChargedBits.geometricMoment degree)
  let f (j : Fin (k+1)) (i : Fin (slotCount p n k)) (z : Seeds p n k) :=
    ChargedWorkMeasure.stageBudget
      (ChargedRefinement.gapAmbiguity (ChargedLevelArithmetic.survival (n+1) (target p k) k j) (n+1))
      a degree (z.1 (cutoffIndex p n k j) (i.castLE (Nat.min_le_left _ _)))
  have hmeas j i : Measurable (f j i) :=
    (ChargedWorkMeasure.stageBudget_measurable _ (ChargedRefinement.gapAmbiguity_measurable _ _) _ _).comp
      (evalGap_preserving p n k j _).measurable
  have hcost j i : ∫⁻ z, f j i z ∂seedMeasure p n k ≤ fee := by
    let q := ChargedLevelArithmetic.survival (n+1) (target p k) k j
    have hq := ChargedLevelArithmetic.survival_valid (n+1) (target p k) k j
    have he := evalGap_preserving p n k j (i.castLE (Nat.min_le_left _ _))
    have hm := ChargedWorkMeasure.stageBudget_measurable (ChargedRefinement.gapAmbiguity q (n+1))
      (ChargedRefinement.gapAmbiguity_measurable _ _) a degree
    change (∫⁻ z, ChargedWorkMeasure.stageBudget (ChargedRefinement.gapAmbiguity q (n+1)) a degree
      (z.1 (cutoffIndex p n k j) (i.castLE (Nat.min_le_left _ _))) ∂seedMeasure p n k) ≤ _
    rw [← lintegral_map hm he.measurable, he.map_eq]
    exact ChargedWorkMeasure.expected_uniform_gapBudget hq.1 hq.2 (n+1) ha degree
  unfold gapBudget
  change (∫⁻ z, ∑ j, ∑ i, f j i z ∂seedMeasure p n k) ≤ _
  refine (ChargedWorkMeasure.sum_charges _ (fun j z => ∑ i, f j i z)
    (fun j => Finset.measurable_sum _ (fun i _ => hmeas j i)) (fun _ => ∑ _ : Fin (slotCount p n k), fee)
    (fun j => ChargedWorkMeasure.sum_charges _ (f j) (hmeas j) (fun _ => fee) (hcost j))).trans_eq ?_
  simp [mul_assoc, fee, mul_add]

end
end KVReads.SharedMarks.ChargedSeedCall

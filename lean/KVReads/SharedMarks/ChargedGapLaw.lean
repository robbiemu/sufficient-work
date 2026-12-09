module

public import KVReads.SharedMarks.ChargedBandLaw
public import KVReads.SharedMarks.ChargedBitsTrace
public import Mathlib.Data.Finset.Sort

/-!
# Fresh gap sampling on successive complements

A band draws independent uniform gap requests, computes its ordered survivor mask,
and installs independent local uniforms on the hits. The recursive call uses fresh
sources on the ordered complement. These operations are expressed as measure maps,
independent products, and sequential binds.
-/

@[expose] public section

open MeasureTheory Set
open scoped ENNReal

namespace KVReads.SharedMarks.ChargedGapLaw

open ChargedBandLaw

noncomputable section

/-- Positions in the current sorted complement that survive the band. -/
def misses {m : ℕ} (b : Fin m → Bool) : Finset (Fin m) := Finset.univ.filter fun i => b i = false

@[simp] theorem mem_misses {m : ℕ} (b : Fin m → Bool) (i : Fin m) :
    i ∈ misses b ↔ b i = false := by simp [misses]

/-- Install local marks at hits and lift each future survivor rank to its former position. -/
def assemble {m : ℕ} (b : Fin m → Bool) (x : (Fin m → ℝ) × (Fin (misses b).card → ℝ)) :
    Fin m → ℝ := fun i =>
  if h : i ∈ misses b then x.2 (((misses b).orderIsoOfFin rfl).symm ⟨i,h⟩) else x.1 i

theorem measurable_assemble {m : ℕ} (b : Fin m → Bool) : Measurable (assemble b) := by
  apply measurable_pi_iff.2
  intro i
  by_cases h : i ∈ misses b
  · simpa only [assemble, dite_eq_left h, Function.comp_def] using
      (measurable_pi_apply (((misses b).orderIsoOfFin rfl).symm ⟨i,h⟩)).comp measurable_snd
  · simpa only [assemble, dite_eq_right h, Function.comp_def] using (measurable_pi_apply i).comp measurable_fst

abbrev rows (m : ℕ) (μ : Measure ℝ) : Measure (Fin m → ℝ) := Measure.pi fun _ => μ

/-- Conditional on an exact mask, lift the smaller independent residual array. -/
theorem assemble_law {m : ℕ} (b : Fin m → Bool) (μ ν : Measure ℝ) [IsProbabilityMeasure μ]
    [IsProbabilityMeasure ν] :
    ((rows m μ).prod (rows (misses b).card ν)).map (assemble b) =
      Measure.pi fun i : Fin m => if i ∈ misses b then ν else μ := by
  classical
  let M := misses b
  let e := M.orderIsoOfFin rfl
  let branch (i : Fin m) := if i ∈ M then ν else μ
  have inst (i : Fin m) : IsProbabilityMeasure (branch i) := by dsimp [branch]; split <;> infer_instance
  change _ = Measure.pi branch
  symm
  apply Measure.pi_eq
  intro S hS
  let L (i : Fin m) := if i ∈ M then univ else S i
  let T (j : Fin M.card) := S (e j).val
  have pre : assemble b ⁻¹' univ.pi S = (univ.pi L) ×ˢ (univ.pi T) := by
    ext z
    change (∀ i ∈ univ, assemble b z i ∈ S i) ↔
      (∀ i ∈ univ, z.1 i ∈ L i) ∧ ∀ j ∈ univ, z.2 j ∈ T j
    simp only [mem_univ, forall_const]
    constructor
    · intro h
      constructor
      · intro i
        by_cases hi : i ∈ M
        · simp [L, hi]
        · have h' := h i
          change (if hi : i ∈ M then z.2 (e.symm ⟨i,hi⟩) else z.1 i) ∈ S i at h'
          rw [dite_eq_right hi] at h'
          simpa only [L, ite_eq_right hi] using h'
      · intro j
        have hj : (e j).val ∈ M := (e j).2
        have h' := h (e j).val
        change (if hi : (e j).val ∈ M then z.2 (e.symm ⟨(e j).val,hi⟩) else z.1 (e j).val) ∈ _ at h'
        rw [dite_eq_left hj] at h'
        have hindex : e.symm ⟨(e j).val, hj⟩ = j := e.symm_apply_apply j
        rw [hindex] at h'
        exact h'
    · rintro ⟨hl, ht⟩ i
      by_cases hi : i ∈ M
      · change (if hi : i ∈ M then z.2 (e.symm ⟨i,hi⟩) else z.1 i) ∈ _
        rw [dite_eq_left hi]
        have h' := ht (e.symm ⟨i,hi⟩)
        have hindex : (e (e.symm ⟨i,hi⟩)).val = i := congrArg Subtype.val (e.apply_symm_apply ⟨i,hi⟩)
        change z.2 (e.symm ⟨i,hi⟩) ∈ S (e (e.symm ⟨i,hi⟩)).val at h'
        rw [hindex] at h'
        exact h'
      · change (if hi : i ∈ M then z.2 (e.symm ⟨i,hi⟩) else z.1 i) ∈ S i
        rw [dite_eq_right hi]
        simpa only [L, ite_eq_right hi] using hl i
  rw [Measure.map_apply (measurable_assemble b) (MeasurableSet.univ_pi hS), pre,
    Measure.prod_prod, Measure.pi_pi, Measure.pi_pi]
  have hsplit (i : Fin m) : branch i (S i) =
      μ (L i) * (if i ∈ M then ν (S i) else 1) := by
    by_cases hi : i ∈ M <;> simp [branch, L, hi]
  simp_rw [hsplit]
  rw [Finset.prod_mul_distrib, Finset.prod_ite_mem_eq]
  congr 1
  calc
    (∏ j, ν (T j)) = ∏ i : M, ν (S i.val) := e.toEquiv.prod_comp (fun i : M => ν (S i.val))
    _ = ∏ i ∈ M, ν (S i) := Finset.prod_coe_sort M (fun i => ν (S i))

/-- A fresh array of unit-gap requests at this band; after the mask, the local
array and the recursive output on all misses use independent sources. -/
def gapLaw (s : ℝ) : List ℝ → (m : ℕ) → Measure (Fin m → ℝ)
  | [], m => rows m (unitLaw.map (affineMark s 1))
  | t :: ts, m =>
    ((rows (m + 1) unitLaw).map (ChargedBits.drawBits (1 - hazard s t) m (m + 1))).bind fun b =>
      ((rows m (unitLaw.map (affineMark s t))).prod (gapLaw t ts (misses b).card)).map (assemble b)

/-- A finite mixture of independent row branches factors when the mask atoms factor. -/
private theorem mask_mixture {m : ℕ} (μ ν : Measure ℝ) [IsProbabilityMeasure μ]
    [IsProbabilityMeasure ν] (P : Measure (Fin m → Bool)) (p q : ℝ≥0∞) [SigmaFinite (p • μ + q • ν)]
    (hmask : ∀ b, P {b} = ∏ i, if b i then p else q) :
    (P.bind fun b => Measure.pi (fun i : Fin m => if i ∈ misses b then ν else μ)) =
      rows m (p • μ + q • ν) := by
  classical
  have hb (b : Fin m → Bool) (i : Fin m) :
      IsProbabilityMeasure (if i ∈ misses b then ν else μ) := by split <;> infer_instance
  symm
  apply Measure.pi_eq
  intro S _
  rw [Measure.bind_apply (MeasurableSet.univ_pi ‹_›) (Measurable.of_discrete.aemeasurable),
    lintegral_fintype]
  simp only [Measure.pi_pi, hmask, add_apply, smul_apply, smul_eq_mul]
  let term (i : Fin m) (b : Bool) := if b then p * μ (S i) else q * ν (S i)
  calc
    _ = ∑ b : Fin m → Bool, ∏ i, term i (b i) := by
      apply Finset.sum_congr rfl
      intro b _
      rw [← Finset.prod_mul_distrib]
      apply Finset.prod_congr rfl
      intro i _
      cases h : b i <;> simp [mem_misses, h, term, mul_comm]
    _ = ∏ i, ∑ x : Bool, term i x := (Fintype.prod_sum term).symm
    _ = _ := by simp [term]

/-- The multilevel addressed experiment and the per-row first-entry experiment
produce the same complete marked array. The number of new independent gap
requests available at the next stage is determined by the current mask. -/
theorem gapLaw_eq_rows (s : ℝ) (ts : List ℝ) (m : ℕ) (hs : s ≤ 1) (hgrid : Valid s ts) :
    gapLaw s ts m = rows m ((seedLaw ts).map (rowMark s ts)) := by
  induction ts generalizing s m with
  | nil => rfl
  | cons t ts ih =>
    obtain ⟨hst, ht, tail⟩ := hgrid
    let p := hazard s t
    let q := 1 - p
    have hp : 0 ≤ p ∧ p ≤ 1 := by
      rcases hs.eq_or_lt with h | h
      · have ht' : t = 1 := le_antisymm ht (h ▸ hst)
        simp [p, hazard, h, ht']
      · exact ⟨div_nonneg (sub_nonneg.mpr hst) (sub_pos.mpr h).le,
          (div_le_one (sub_pos.mpr h)).2 (sub_le_sub_right ht _)⟩
    have hq : 0 ≤ q ∧ q ≤ 1 := ⟨sub_nonneg.mpr hp.2, sub_le_self _ hp.1⟩
    let P := (rows (m + 1) unitLaw).map (ChargedBits.drawBits q m (m + 1))
    let μ := unitLaw.map (affineMark s t)
    let ν := (seedLaw ts).map (rowMark t ts)
    have ma : Measurable (affineMark s t) := by unfold affineMark; fun_prop
    have : IsProbabilityMeasure μ := Measure.isProbabilityMeasure_map_iff ma.aemeasurable |>.2 inferInstance
    have : IsProbabilityMeasure ν :=
      Measure.isProbabilityMeasure_map_iff (measurable_rowMark t ts).aemeasurable |>.2 inferInstance
    have : IsProbabilityMeasure (ENNReal.ofReal p • μ + ENNReal.ofReal q • ν) := by
      rw [← rowMark_law_cons s t ts hs hst ht]
      exact Measure.isProbabilityMeasure_map_iff (measurable_rowMark s (t :: ts)).aemeasurable |>.2 inferInstance
    have hmask (b : Fin m → Bool) : P {b} = ∏ i, if b i then ENNReal.ofReal p else ENNReal.ofReal q := by
      rw [show P = _ from rfl, Measure.map_apply (ChargedBits.measurable_drawBits hq.1 hq.2 m (m + 1) le_rfl)
        (measurableSet_singleton b)]
      change (Measure.pi fun _ : Fin (m+1) => intervalLaw 0 1) {w | ChargedBits.drawBits q m (m+1) w = b} = _
      simpa only [show 1 - q = p by dsimp [q]; ring] using
        ChargedBits.drawBits_atom hq.1 hq.2 m (m + 1) le_rfl b
    have hbranch (b : Fin m → Bool) :
        ((rows m μ).prod (gapLaw t ts (misses b).card)).map (assemble b) =
          Measure.pi (fun i : Fin m => if i ∈ misses b then ν else μ) := by
      rw [ih t _ ht tail]
      exact assemble_law b μ ν
    change (P.bind fun b => ((rows m μ).prod (gapLaw t ts (misses b).card)).map (assemble b)) = _
    simp_rw [hbranch]
    rw [mask_mixture μ ν P (ENNReal.ofReal p) (ENNReal.ofReal q) hmask, rowMark_law_cons s t ts hs hst ht]

/-- In particular, the complete tape from fresh independent addressed draws is iid uniform.
This is an equality of measures on the full vector, so it transports every measurable
observable of an adaptive paid run. -/
theorem freshGapTape_law (ts : List ℝ) (m : ℕ) (hgrid : Valid 0 ts) :
    gapLaw 0 ts m = ChargedAccuracy.tapeLaw (Fin m) := by
  rw [gapLaw_eq_rows 0 ts m zero_le_one hgrid, rowMark_law 0 ts zero_lt_one hgrid]

end
end KVReads.SharedMarks.ChargedGapLaw

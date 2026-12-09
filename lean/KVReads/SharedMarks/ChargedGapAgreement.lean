module

public import KVReads.SharedMarks.ChargedGapEntry

/-! Agreement of every fresh gap mask with the nested projections on the common uniform tape. -/

@[expose] public section

open MeasureTheory Set

namespace KVReads.SharedMarks.ChargedGapLaw

open ChargedBandLaw

noncomputable section

def ValidLocals {n : ℕ} {ts : List ℝ} (l : LocalSeeds n ts) : Prop :=
  ∀ j i, l j i ∈ Ioc (0 : ℝ) 1

private theorem affine_bounds {s t w : ℝ} (hst : s ≤ t) (hw : w ∈ Ioc 0 1) :
    s ≤ affineMark s t w ∧ affineMark s t w ≤ t := by
  have hn := mul_nonneg (sub_nonneg.mpr hst) hw.1.le
  have hu := mul_le_mul_of_nonneg_left hw.2 (sub_nonneg.mpr hst)
  unfold affineMark
  constructor <;> linarith

theorem rawMarks_bounds {n : ℕ} (s : ℝ) (ts : List ℝ) {m : ℕ} (layout : Fin m ↪o Fin n)
    (g : GapSeeds n ts) (l : LocalSeeds n ts) (hs : s ≤ 1) (hg : Valid s ts) (hl : ValidLocals l)
    (i : Fin m) : s ≤ rawMarks s ts layout g l i ∧ rawMarks s ts layout g l i ≤ 1 := by
  induction ts generalizing s m with
  | nil => exact affine_bounds hs (hl 0 (layout i))
  | cons t ts ih =>
    obtain ⟨hst, ht, tail⟩ := hg
    let b := ChargedBits.drawBits (1-hazard s t) m (n+1) (g 0)
    by_cases hi : i ∈ misses b
    · let rank := ((misses b).orderIsoOfFin rfl).symm ⟨i,hi⟩
      have h := ih t (nextLayout layout b) (fun j => g j.succ) (fun j => l j.succ) ht tail
        (fun j => hl j.succ) rank
      dsimp only [b] at hi
      simp only [rawMarks, assemble, dite_eq_left hi]
      exact ⟨hst.trans h.1, h.2⟩
    · dsimp only [b] at hi
      simp only [rawMarks, assemble, dite_eq_right hi]
      have h := affine_bounds hst (hl 0 (layout i))
      exact ⟨h.1, h.2.trans ht⟩

/-- Ordered survivor masks agree along the whole recursion wherever no complete mark
lies on a planned threshold. The excluded threshold ties have probability zero. -/
theorem gapAgrees_of_avoids {n : ℕ} (s : ℝ) (ts : List ℝ) {m : ℕ} (layout : Fin m ↪o Fin n)
    (g : GapSeeds n ts) (l : LocalSeeds n ts) (hs : s ≤ 1) (hg : Valid s ts) (hl : ValidLocals l)
    (avoid : ∀ i t, t ∈ ts → rawMarks s ts layout g l i ≠ t) :
    GapAgrees s ts g (rawMarks s ts layout g l) := by
  induction ts generalizing s m with
  | nil => trivial
  | cons t ts ih =>
    obtain ⟨hst, ht, tail⟩ := hg
    let b := ChargedBits.drawBits (1-hazard s t) m (n+1) (g 0)
    let gt : GapSeeds n ts := fun j => g j.succ
    let lt' : LocalSeeds n ts := fun j => l j.succ
    let future := rawMarks t ts (nextLayout layout b) gt lt'
    let u := rawMarks s (t :: ts) layout g l
    let x : (Fin m → ℝ) × (Fin (misses b).card → ℝ) :=
      (fun j => affineMark s t (l 0 (layout j)), future)
    have hm : u = assemble b x := rfl
    have hmiss : (fun j => u ((misses b).orderEmbOfFin rfl j)) = future :=
      funext fun j => (congrFun hm _).trans (assemble_miss b x j)
    change (∀ i, b i = true ↔ u i ≤ t) ∧ GapAgrees t ts gt (fun j => u ((misses b).orderEmbOfFin rfl j))
    constructor
    · intro i
      by_cases hi : i ∈ misses b
      · have hb := (mem_misses b i).1 hi
        have he : u i = future (((misses b).orderIsoOfFin rfl).symm ⟨i,hi⟩) := by
          rw [hm]
          simp only [assemble, dite_eq_left hi, x]
        have htlow := (rawMarks_bounds t ts (nextLayout layout b) gt lt' ht tail
          (fun j => hl j.succ) (((misses b).orderIsoOfFin rfl).symm ⟨i,hi⟩)).1
        have hne : u i ≠ t := avoid i t List.mem_cons_self
        have hbig : ¬ u i ≤ t := fun h => hne (le_antisymm h (he ▸ htlow))
        simp [hb, hbig]
      · have hb : b i = true := by simpa using hi
        have he : u i = affineMark s t (l 0 (layout i)) := by
          rw [hm]
          simp only [assemble, dite_eq_right hi, x]
        rw [he]
        exact ⟨fun _ => (affine_bounds hst (hl 0 (layout i))).2, fun _ => hb⟩
    · rw [hmiss]
      apply ih t (nextLayout layout b) gt lt' ht tail (fun j => hl j.succ)
      intro j a ha
      change future j ≠ a
      rw [← show u ((misses b).orderEmbOfFin rfl j) = future j from congrFun hmiss j]
      exact avoid _ _ (List.mem_cons_of_mem t ha)

private theorem unitLaw_ae_ne (a : ℝ) : ∀ᵐ w ∂unitLaw, w ≠ a := by
  have : NullSingletonClass unitLaw := ⟨fun w => by
    change ProbabilityTheory.cond volume (Ioc (0 : ℝ) 1) {w} = 0
    rw [ProbabilityTheory.cond_apply measurableSet_Ioc, measure_mono_null inter_subset_right (measure_singleton w),
      mul_zero]⟩
  exact Measure.ae_ne _ a

theorem ae_validLocals (n : ℕ) (ts : List ℝ) : ∀ᵐ l ∂localSeedsLaw n ts, ValidLocals l := by
  have hw : ∀ᵐ w ∂unitLaw, w ∈ Ioc (0 : ℝ) 1 :=
    (mem_ae_iff_prob_eq_one measurableSet_Ioc).2 (supported_probability [])
  apply ae_all_iff.2
  intro j
  apply ae_all_iff.2
  intro i
  exact ((measurePreserving_eval (fun _ : Fin n => unitLaw) i).comp
    (measurePreserving_eval (fun _ : Fin (ts.length+1) => rows n unitLaw) j)).quasiMeasurePreserving.ae hw

theorem almostSure_gapAgrees (n : ℕ) (ts : List ℝ) (hgrid : Valid 0 ts) :
    ∀ᵐ z ∂(gapSeedsLaw n ts).prod (localSeedsLaw n ts),
      GapAgrees 0 ts z.1 (rawMarks 0 ts (RelEmbedding.refl (α := Fin n) (· ≤ ·)) z.1 z.2) := by
  let layout := RelEmbedding.refl (α := Fin n) (· ≤ ·)
  have hm : MeasurePreserving (fun z : GapSeeds n ts × LocalSeeds n ts => rawMarks 0 ts layout z.1 z.2)
      ((gapSeedsLaw n ts).prod (localSeedsLaw n ts)) (ChargedAccuracy.tapeLaw (Fin n)) :=
    ⟨(rawMarks_preserving 0 ts layout zero_le_one hgrid).measurable, rawMarks_tapeLaw n ts hgrid⟩
  have hav : ∀ᵐ u ∂ChargedAccuracy.tapeLaw (Fin n), ∀ (i : Fin n) (j : Fin ts.length), u i ≠ ts.get j := by
    apply ae_all_iff.2
    intro i
    apply ae_all_iff.2
    intro j
    exact (measurePreserving_eval (fun _ : Fin n => unitLaw) i).quasiMeasurePreserving.ae (unitLaw_ae_ne _)
  filter_upwards [hm.quasiMeasurePreserving.ae hav,
    (measurePreserving_snd (μ := gapSeedsLaw n ts)).quasiMeasurePreserving.ae (ae_validLocals n ts)] with z hz hl
  apply gapAgrees_of_avoids 0 ts layout z.1 z.2 zero_le_one hgrid hl
  intro i t ht
  obtain ⟨j,rfl⟩ := List.mem_iff_get.1 ht
  exact hz i j

end
end KVReads.SharedMarks.ChargedGapLaw

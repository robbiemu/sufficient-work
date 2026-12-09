module

public import KVReads.SharedMarks.ChargedGapLaw

/-!
# A common independent source for the addressed bands

The gap and local arrays are independent of each other. A band's local entry
is indexed by its original row, while the gap positions are ranks in the current
sorted complement. An additional local array supplies the residual interval.
-/

@[expose] public section

open MeasureTheory ProbabilityTheory Set

namespace KVReads.SharedMarks.ChargedGapLaw

open ChargedBandLaw

noncomputable section

abbrev GapSeeds (n : ℕ) (ts : List ℝ) := Fin ts.length → Fin (n + 1) → ℝ
abbrev LocalSeeds (n : ℕ) (ts : List ℝ) := Fin (ts.length + 1) → Fin n → ℝ

abbrev gapSeedsLaw (n : ℕ) (ts : List ℝ) : Measure (GapSeeds n ts) :=
  Measure.pi fun _ => rows (n + 1) unitLaw

abbrev localSeedsLaw (n : ℕ) (ts : List ℝ) : Measure (LocalSeeds n ts) :=
  Measure.pi fun _ => rows n unitLaw

def nextLayout {m n : ℕ} (layout : Fin m ↪o Fin n) (b : Fin m → Bool) :
    Fin (misses b).card ↪o Fin n := ((misses b).orderEmbOfFin rfl).trans layout

/-- Each current survivor's first entry can be decided from just the gap arrays. -/
def entryBand {n : ℕ} (s : ℝ) : (ts : List ℝ) → {m : ℕ} → (Fin m ↪o Fin n) →
    GapSeeds n ts → Fin m → Option (Fin ts.length)
  | [], _, _, _, _ => none
  | t :: ts, m, layout, g, i =>
    let b := ChargedBits.drawBits (1 - hazard s t) m (n + 1) (g 0)
    if h : i ∈ misses b then
      (entryBand t ts (nextLayout layout b) (fun j => g j.succ)
        (((misses b).orderIsoOfFin rfl).symm ⟨i,h⟩)).map Fin.succ
    else some 0

/-- Run independent gap requests on the sorted complement, install local words by
original row address, and use the terminal local stream on all residual survivors. -/
def rawMarks {n : ℕ} (s : ℝ) : (ts : List ℝ) → {m : ℕ} → (Fin m ↪o Fin n) →
    GapSeeds n ts → LocalSeeds n ts → Fin m → ℝ
  | [], _, layout, _, l, i => affineMark s 1 (l 0 (layout i))
  | t :: ts, m, layout, g, l, i =>
    let b := ChargedBits.drawBits (1 - hazard s t) m (n + 1) (g 0)
    assemble b ((fun j => affineMark s t (l 0 (layout j))),
      rawMarks t ts (nextLayout layout b) (fun j => g j.succ) (fun j => l j.succ)) i

private theorem local_preserving {m n : ℕ} (layout : Fin m ↪o Fin n) (f : ℝ → ℝ) (hf : Measurable f) :
    MeasurePreserving (fun z i => f (z (layout i))) (rows n unitLaw) (rows m (unitLaw.map f)) := by
  have hm (i : Fin m) : Measurable (fun z : Fin n → ℝ => f (z (layout i))) :=
    hf.comp (measurable_pi_apply _)
  refine ⟨measurable_pi_iff.2 hm, ?_⟩
  have hind : iIndepFun (fun (i : Fin m) (z : Fin n → ℝ) => f (z (layout i))) (rows n unitLaw) :=
    iIndepFun.precomp layout.injective (iIndepFun_pi (μ := fun _ : Fin n => unitLaw)
      (X := fun _ => f) (fun _ => hf.aemeasurable))
  rw [(iIndepFun_iff_map_fun_eq_pi_map (fun i => (hm i).aemeasurable)).1 hind]
  congr 1
  funext i
  change ((rows n unitLaw).map (f ∘ Function.eval (layout i))) = _
  rw [← Measure.map_map hf (measurable_pi_apply _), (measurePreserving_eval _ (layout i)).map_eq]

private theorem split_preserving {A : Type*} [MeasurableSpace A] (μ : Measure A)
    [IsProbabilityMeasure μ] (k : ℕ) :
    MeasurePreserving (fun z : Fin (k + 1) → A => (z 0, fun j : Fin k => z j.succ))
      (Measure.pi fun _ => μ) (μ.prod (Measure.pi fun _ : Fin k => μ)) := by
  convert measurePreserving_piFinSuccAbove (fun _ : Fin (k + 1) => μ) 0 using 1
  funext z
  ext j
  · rfl
  · simp [MeasurableEquiv.piFinSuccAbove, Fin.zero_succAbove, Fin.tail]

private theorem reorder_preserving {A B C D : Type*} [MeasurableSpace A] [MeasurableSpace B]
    [MeasurableSpace C] [MeasurableSpace D] (a : Measure A) (b : Measure B)
    (c : Measure C) (d : Measure D) [IsProbabilityMeasure a] [IsProbabilityMeasure b]
    [IsProbabilityMeasure c] [IsProbabilityMeasure d] :
    MeasurePreserving (fun x : (A × B) × (C × D) => (x.1.1, x.2.1, x.1.2, x.2.2))
      ((a.prod b).prod (c.prod d)) (a.prod (c.prod (b.prod d))) := by
  have hswap := (Measure.measurePreserving_swap (μ := b) (ν := c)).prod (MeasurePreserving.id d)
  have hmove := (measurePreserving_prodAssoc c b d).comp (hswap.comp
    (MeasurePreserving.symm _ (measurePreserving_prodAssoc b c d)))
  exact ((MeasurePreserving.id a).prod hmove).comp (measurePreserving_prodAssoc a b (c.prod d))

def splitSources {n : ℕ} {t : ℝ} {ts : List ℝ} (z : GapSeeds n (t :: ts) × LocalSeeds n (t :: ts)) :
    (Fin (n + 1) → ℝ) × (Fin n → ℝ) × (GapSeeds n ts × LocalSeeds n ts) :=
  (z.1 0, z.2 0, (fun j => z.1 j.succ), (fun j => z.2 j.succ))

theorem splitSources_preserving (n : ℕ) (t : ℝ) (ts : List ℝ) :
    MeasurePreserving (@splitSources n t ts) ((gapSeedsLaw n (t :: ts)).prod (localSeedsLaw n (t :: ts)))
      ((rows (n+1) unitLaw).prod ((rows n unitLaw).prod ((gapSeedsLaw n ts).prod (localSeedsLaw n ts)))) :=
  (reorder_preserving _ _ _ _).comp ((split_preserving _ ts.length).prod (split_preserving _ (ts.length + 1)))

/-- Push an independent product through a finite first decision and then its selected continuation. -/
private theorem mask_then {A B C X : Type*} [MeasurableSpace A] [MeasurableSpace B]
    [MeasurableSpace C] [Fintype C] [MeasurableSingletonClass C] [MeasurableSpace X]
    (μ : Measure A) (ν : Measure B) [IsProbabilityMeasure ν]
    (f : A → C) (hf : Measurable f) (k : C → B → X) (hk : ∀ c, Measurable (k c)) :
    MeasurePreserving (fun z : A × B => k (f z.1) z.2) (μ.prod ν)
      ((μ.map f).bind fun c => ν.map (k c)) := by
  have hunc : Measurable (fun z : C × B => k z.1 z.2) := measurable_from_prod_countable_right hk
  have hm : Measurable (fun z : A × B => k (f z.1) z.2) := hunc.comp ((hf.comp measurable_fst).prodMk measurable_snd)
  refine ⟨hm, ?_⟩
  ext e he
  rw [Measure.map_apply hm he, Measure.prod_apply (hm he), Measure.bind_map hf.aemeasurable
    Measurable.of_discrete.aemeasurable, Measure.bind_apply he]
  · exact lintegral_congr fun x => (Measure.map_apply (hk (f x)) he).symm
  · exact ((Measurable.of_discrete (f := fun c : C => ν.map (k c))).comp hf).aemeasurable

/-- On the rectangular product of all independent request and local tapes, the
actual sequential complement sampler has the finite-band law. -/
theorem rawMarks_preserving {n : ℕ} (s : ℝ) (ts : List ℝ) {m : ℕ} (layout : Fin m ↪o Fin n)
    (hs : s ≤ 1) (hgrid : Valid s ts) :
    MeasurePreserving (fun z : GapSeeds n ts × LocalSeeds n ts => rawMarks s ts layout z.1 z.2)
      ((gapSeedsLaw n ts).prod (localSeedsLaw n ts)) (gapLaw s ts m) := by
  induction ts generalizing s m with
  | nil =>
    exact (local_preserving layout (affineMark s 1) (by unfold affineMark; fun_prop)).comp
      ((measurePreserving_eval (fun _ : Fin 1 => rows n unitLaw) 0).comp measurePreserving_snd)
  | cons t ts ih =>
    obtain ⟨hst, ht, tail⟩ := hgrid
    let q := 1 - hazard s t
    have hp : 0 ≤ hazard s t ∧ hazard s t ≤ 1 := by
      rcases hs.eq_or_lt with h | h
      · have he : t = 1 := le_antisymm ht (h ▸ hst)
        simp [hazard, h, he]
      · exact ⟨div_nonneg (sub_nonneg.mpr hst) (sub_pos.mpr h).le,
          (div_le_one (sub_pos.mpr h)).2 (sub_le_sub_right ht _)⟩
    have hq : 0 ≤ q ∧ q ≤ 1 := ⟨sub_nonneg.mpr hp.2, sub_le_self _ hp.1⟩
    have hlen : m + 1 ≤ n + 1 := by
      have := Fintype.card_le_of_injective layout layout.injective
      simpa using this
    let draw := ChargedBits.drawBits q m (n+1)
    let run (b : Fin m → Bool) (z : (Fin n → ℝ) × (GapSeeds n ts × LocalSeeds n ts)) :=
      assemble b (fun i => affineMark s t (z.1 (layout i)),
        rawMarks t ts (nextLayout layout b) z.2.1 z.2.2)
    have localLaw := local_preserving layout (affineMark s t) (by unfold affineMark; fun_prop)
    have hrun (b : Fin m → Bool) : MeasurePreserving (run b)
        ((rows n unitLaw).prod ((gapSeedsLaw n ts).prod (localSeedsLaw n ts)))
        (((rows m (unitLaw.map (affineMark s t))).prod (gapLaw t ts (misses b).card)).map (assemble b)) :=
      (show MeasurePreserving (assemble b) _ _ from ⟨measurable_assemble b, rfl⟩).comp
        (localLaw.prod (ih t (nextLayout layout b) ht tail))
    have h := (mask_then _ _ draw (ChargedBits.measurable_drawBits hq.1 hq.2 _ _ hlen) run
      (fun b => (hrun b).measurable)).comp (splitSources_preserving n t ts)
    have he : (rows (n+1) unitLaw).map draw =
        (rows (m+1) unitLaw).map (ChargedBits.drawBits q m (m+1)) :=
      (ChargedBits.drawBits_law hq.1 hq.2 _ _ hlen).trans (ChargedBits.drawBits_law hq.1 hq.2 _ _ le_rfl).symm
    simp_rw [(hrun _).map_eq] at h
    rw [he] at h
    exact h

/-- The fresh global source, grouping all gap requests separately from all local uniforms. -/
theorem rawMarks_tapeLaw (n : ℕ) (ts : List ℝ) (hgrid : Valid 0 ts) :
    (((gapSeedsLaw n ts).prod (localSeedsLaw n ts)).map
      (fun z => rawMarks 0 ts (RelEmbedding.refl (α := Fin n) (· ≤ ·)) z.1 z.2)) = ChargedAccuracy.tapeLaw (Fin n) :=
  (rawMarks_preserving 0 ts _ zero_le_one hgrid).map_eq.trans (freshGapTape_law ts n hgrid)

end
end KVReads.SharedMarks.ChargedGapLaw

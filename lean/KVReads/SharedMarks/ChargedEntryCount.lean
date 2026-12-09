module

public import KVReads.SharedMarks.ChargedSeedWork
public import KVReads.SharedMarks.ChargedGapEntry

/-!
# Counting all prospective shared mark allocations

At most one band allocates a local stream for each row. On the coupled
input this happens exactly when the row belongs to the final envelope.
-/

@[expose] public section

open MeasureTheory Set
open scoped ENNReal unitInterval

namespace KVReads.SharedMarks.ChargedSeedCall

open ChargedAccuracy ChargedGrid ChargedGapLaw ChargedReader

noncomputable section

private theorem entry_some_iff {n : ℕ} (s : ℝ) (ts : List ℝ) {m : ℕ} (layout : Fin m ↪o Fin n)
    (g : GapSeeds n ts) (u : Fin m → ℝ) (h : GapAgrees s ts g u) (i : Fin m) :
    (entryBand s ts layout g i).isSome = true ↔ ∃ t ∈ ts, u i ≤ t := by
  induction ts generalizing s m with
  | nil => simp [entryBand]
  | cons t ts ih =>
    let b := ChargedBits.drawBits (1-ChargedBandLaw.hazard s t) m (n+1) (g 0)
    have he : b i = true ↔ u i ≤ t := h.1 i
    by_cases hi : b i = true
    · have hmiss : i ∉ misses b := by simp [misses, hi]
      have hmiss' : i ∉ misses (ChargedBits.drawBits (1-ChargedBandLaw.hazard s t) m (n+1) (g 0)) := hmiss
      simp only [entryBand, dite_eq_right hmiss', Option.isSome_some, true_iff]
      exact ⟨t, by simp, he.mp hi⟩
    · have hmiss : i ∈ misses b := by simp [misses, Bool.eq_false_iff.mpr hi]
      let e := (misses b).orderIsoOfFin rfl
      let row := e.symm ⟨i, hmiss⟩
      have hrow : (misses b).orderEmbOfFin rfl row = i := by
        exact congrArg Subtype.val (e.apply_symm_apply ⟨i, hmiss⟩)
      have hmiss' : i ∈ misses (ChargedBits.drawBits (1-ChargedBandLaw.hazard s t) m (n+1) (g 0)) := hmiss
      simp only [entryBand, dite_eq_left hmiss', Option.isSome_map]
      have hind := ih t (nextLayout layout b) (fun j => g j.succ)
        (fun j => u ((misses b).orderEmbOfFin rfl j)) h.2 row
      rw [hrow] at hind
      change (entryBand t ts (nextLayout layout b) (fun j => g j.succ) row).isSome = true ↔ _
      rw [hind]
      constructor
      · rintro ⟨x, hx, hh⟩
        exact ⟨x, List.mem_cons.mpr (Or.inr hx), hh⟩
      · rintro ⟨x, hx, hh⟩
        obtain rfl | hx := List.mem_cons.mp hx
        · exact (hi (he.mpr hh)).elim
        · exact ⟨x, hx, hh⟩

variable {H : Type*} [Fintype H] {n : ℕ}

theorem entered_measurable (p : Parameters H) (k : ℕ) (j : Fin (k + 1)) (i : Fin n) :
    MeasurableSet (entered p k j i) :=
  measurableSet_entryBand 0 _ _ zero_le_one (valid_cutoffs p n k) i _

private theorem entered_pairwise (p : Parameters H) (k : ℕ) (i : Fin n) :
    Pairwise (fun a b => Disjoint (entered p k a i) (entered p k b i)) := by
  intro a b hab
  refine disjoint_left.mpr fun z ha hb => hab ?_
  have ht : some (cutoffIndex p n k a) = some (cutoffIndex p n k b) := ha.symm.trans hb
  exact Fin.ext (congrArg (fun j : Fin (cutoffs p n k).length => j.val) (Option.some.inj ht))

private theorem level_event_iff (p : Parameters H) (k : ℕ) (x : ℝ) :
    (∃ t ∈ cutoffs p n k, x ≤ t) ↔ x ≤ (terminal (n+1) (target p k) : ℝ) := by
  have hlast : levelCut p n k (Fin.last k) = (terminal (n+1) (target p k) : ℝ) :=
    dyadicCutoff_last _ _ _
  constructor
  · rintro ⟨t, ht, hx⟩
    obtain ⟨j, _, rfl⟩ := List.mem_map.mp ht
    exact hx.trans ((levelCut_mono p n k (Fin.le_last j)).trans_eq hlast)
  · intro hx
    refine ⟨levelCut p n k (Fin.last k), List.mem_map.mpr ⟨_, List.mem_finRange _, rfl⟩, ?_⟩
    rwa [hlast]

theorem entered_final (p : Parameters H) (k : ℕ) (z : Seeds p n k)
    (h : GapAgrees 0 (cutoffs p n k) z.1 (assembled p n k z)) (i : Fin n) :
    (∃ j, z.1 ∈ entered p k j i) ↔
      assembled p n k z i ≤ (terminal (n + 1) (target p k) : ℝ) := by
  have he := entry_some_iff 0 (cutoffs p n k) (RelEmbedding.refl (α := Fin n) (· ≤ ·)) z.1
    (assembled p n k z) h i
  refine (?_ : _ ↔ _).trans (he.trans (level_event_iff p k _))
  let b := entryBand 0 (cutoffs p n k) (RelEmbedding.refl (α := Fin n) (· ≤ ·)) z.1 i
  change (∃ j, b = some (cutoffIndex p n k j)) ↔ b.isSome = true
  cases hcase : b with
  | none => simp
  | some j =>
    let nidx := j.cast (cutoffs_length p n k)
    have hh : cutoffIndex p n k nidx = j := by
      apply Fin.ext
      rfl
    constructor
    · intro _
      rfl
    · intro _
      exact ⟨nidx, congrArg some hh.symm⟩

theorem entryMass_bound (p : Parameters H) (k : ℕ) (hK : 0 < target p k)
    (hn : target p k ≤ n+1)
    (hae : ∀ᵐ z : Seeds p n k ∂seedMeasure p n k,
      GapAgrees 0 (cutoffs p n k) z.1 (assembled p n k z)) :
    entryMass p n k ≤ ENNReal.ofReal (2 * target p k) := by
  let ts := cutoffs p n k
  let μ := gapSeedsLaw n ts
  let ν := localSeedsLaw n ts
  let t := terminal (n + 1) (target p k)
  have hfor (i : Fin n) : μ (⋃ j, entered p k j i) = ENNReal.ofReal (t : ℝ) := by
    let starts := ⋃ j, entered p k j i
    let hit := {u : Fin n → ℝ | u i ≤ (t : ℝ)}
    have hms : MeasurableSet starts := MeasurableSet.iUnion fun j => entered_measurable p k j i
    have hh : MeasurableSet hit := (measurable_pi_apply i) measurableSet_Iic
    have hmeq : Prod.fst ⁻¹' starts =ᵐ[μ.prod ν] assembled p n k ⁻¹' hit := by
      filter_upwards [hae] with z hz
      have h := entered_final p k z hz i
      simpa only [mem_preimage, starts, mem_iUnion, hit, mem_ofPred] using h
    have hmp := (assembled_preserving p n k).measure_preimage hh.nullMeasurableSet
    have hmarg := (measurePreserving_fst (μ := μ) (ν := ν)).measure_preimage hms.nullMeasurableSet
    calc
      _ = (μ.prod ν) (Prod.fst ⁻¹' starts) := hmarg.symm
      _ = (μ.prod ν) (assembled p n k ⁻¹' hit) := measure_congr hmeq
      _ = tapeLaw (Fin n) hit := hmp
      _ = intervalLaw 0 1 (Iic (t : ℝ)) :=
        (measurePreserving_eval (fun _ : Fin n => intervalLaw 0 1) i).measure_preimage
          measurableSet_Iic.nullMeasurableSet
      _ = ENNReal.ofReal ((intervalLaw 0 1).real (Iic (t : ℝ))) :=
        (ENNReal.ofReal_toReal (measure_ne_top _ _)).symm
      _ = ENNReal.ofReal (t : ℝ) := congrArg ENNReal.ofReal (unitHit_probability t.2.1 t.2.2)
  have hs : ∀ i : Fin n, ∑ j, μ (entered p k j i) = ENNReal.ofReal (t : ℝ) := by
    intro i
    calc
      _ = ∑' j : Fin (k+1), μ (entered p k j i) := (tsum_fintype _).symm
      _ = μ (⋃ j, entered p k j i) :=
        (measure_iUnion (entered_pairwise p k i) (fun j => entered_measurable p k j i)).symm
      _ = _ := hfor i
  change (∑ j, ∑ i, μ (entered p k j i)) ≤ _
  rw [Finset.sum_comm]
  simp only [hs, Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
  rw [← ENNReal.ofReal_natCast, ← ENNReal.ofReal_mul (by positivity)]
  apply ENNReal.ofReal_le_ofReal
  refine (mul_le_mul_of_nonneg_right (show (n : ℝ) ≤ ((n + 1 : ℕ) : ℝ) by norm_cast; omega) t.2.1).trans ?_
  exact (terminal_bounds hK hn).2.le

end
end KVReads.SharedMarks.ChargedSeedCall

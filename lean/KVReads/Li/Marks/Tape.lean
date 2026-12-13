module

public import KVReads.Li.Marks.Basic

/-!
# The single-band coupling

A gap slot is indexed by its request number, a local slot by its row.
The complete tape has independent uniform coordinates. On a proposed row
the mark is the cap times the one local seed used by every test.
-/

@[expose] public section

open MeasureTheory Set
open scoped ENNReal

namespace KVReads.Li.Marks

open SharedMarks ChargedBits ChargedRefinement ChargedGapLaw ChargedBandLaw

noncomputable section

variable {m : ℕ} {c : ℚ}

theorem gap_array_preserving (m : ℕ) :
    MeasurePreserving (fun z : Seed m => z.1 0) (source m) (rows (m+1) unitLaw) :=
  (measurePreserving_eval (fun _ : Fin 1 => rows (m+1) unitLaw) 0).comp
    (measurePreserving_fst (ν := localSeedsLaw m [0]))

theorem local_array_preserving (m : ℕ) :
    MeasurePreserving (fun z : Seed m => z.2 0) (source m) (rows m unitLaw) :=
  (measurePreserving_eval (fun _ : Fin 2 => rows m unitLaw) 0).comp
    (measurePreserving_snd (μ := gapSeedsLaw m [0]))

theorem gap_preserving (j : Fin (m+1)) :
    MeasurePreserving (fun z : Seed m => z.1 0 j) (source m) unitLaw :=
  (measurePreserving_eval (fun _ : Fin (m+1) => unitLaw) j).comp (gap_array_preserving m)

theorem local_preserving (i : Fin m) :
    MeasurePreserving (fun z : Seed m => z.2 0 i) (source m) unitLaw :=
  (measurePreserving_eval (fun _ : Fin m => unitLaw) i).comp (local_array_preserving m)

/-- The unused second local array is marginalized out. Arbitrary prefixes of
all streams that can be touched have exactly the product fair-bit mass. -/
theorem fair_prefixes (g : Fin (m+1) → ℕ) (l : Fin m → ℕ)
    (gb : ∀ j, Fin (g j) → Bool) (lb : ∀ i, Fin (l i) → Bool) :
    source m {z |
      (∀ j, (fun b : Fin (g j) => (digits z).gap j b.val) = gb j) ∧
      (∀ i, (fun b : Fin (l i) => (digits z).mark i b.val) = lb i)} =
    (∏ j, ENNReal.ofReal (1/(2:ℝ)^(g j))) * ∏ i, ENNReal.ofReal (1/(2:ℝ)^(l i)) := by
  let A := {w : Fin (m+1) → ℝ | ∀ j, (fun b : Fin (g j) => uniformBit (w j) b.val) = gb j}
  let B := {w : Fin m → ℝ | ∀ i, (fun b : Fin (l i) => uniformBit (w i) b.val) = lb i}
  let Ag : Fin 1 → Set (Fin (m+1) → ℝ) := fun _ => A
  let Bl : Fin 2 → Set (Fin m → ℝ) := fun j => if j = 0 then B else univ
  have joint : {z : Seed m |
      (∀ j, (fun b : Fin (g j) => (digits z).gap j b.val) = gb j) ∧
      (∀ i, (fun b : Fin (l i) => (digits z).mark i b.val) = lb i)} =
        univ.pi Ag ×ˢ univ.pi Bl := by
    ext z
    simp [mem_pi, Ag, Bl, digits, A, B]
  rw [joint, source, Measure.prod_prod, Measure.pi_pi, Measure.pi_pi]
  simp [Ag, Bl, Fin.prod_univ_two, A, B, independent_prefix_mass, rows, unitLaw]

private theorem valid_cap (hc : 0 < c) (hc1 : c ≤ 1) : ChargedBandLaw.Valid 0 [(c:ℝ)] :=
  ⟨by exact_mod_cast hc.le, by exact_mod_cast hc1, trivial⟩

theorem tape_preserving (m : ℕ) (hc : 0 < c) (hc1 : c ≤ 1) :
    MeasurePreserving (tape (m:=m) c) (source m) (ChargedAccuracy.tapeLaw (Fin m)) :=
  ⟨(rawMarks_preserving (n := m) 0 [c] (RelEmbedding.refl (α := Fin m) (· ≤ ·))
    zero_le_one (valid_cap hc hc1)).measurable, rawMarks_tapeLaw m [c] (valid_cap hc hc1)⟩

def flag (c : ℚ) (z : Seed m) : Fin m → Bool :=
  drawBits (1 - (c:ℝ)) m (m+1) (z.1 0)

theorem survival_nonneg (hc1 : c ≤ 1) : 0 ≤ 1 - c := sub_nonneg.mpr hc1

theorem survival_unit (hc : 0 < c) : 1 - c ≤ 1 := sub_le_self _ hc.le

theorem flag_mark (c : ℚ) (z : Seed m) (i : Fin m) (hi : flag c z i = true) :
    tape c z i = (c:ℝ) * z.2 0 i := by
  unfold tape
  rw [rawMarks_entryWord]
  unfold flag at hi
  simp [entryBand, entryWord, leftCut, hazard, affineMark, hi]

/-- The joint event also identifies the support used by the numerical
tests. No decision is taken using a completed real tape. -/
structure Coupled (c : ℚ) (z : Seed m) : Prop where
  gap : ∀ j, z.1 0 j ∈ Ioc (0:ℝ) 1
  localSeed : ∀ i, z.2 0 i ∈ Ioc (0:ℝ) 1
  tapeUnit : ∀ i, tape c z i ∈ Ioc (0:ℝ) 1
  agrees : ∀ i, flag c z i = true ↔ tape c z i ≤ (c:ℝ)

theorem unit_support : ∀ᵐ w ∂unitLaw, w ∈ Ioc (0:ℝ) 1 := by
  have hu : unitLaw = volume.restrict (Ioc (0:ℝ) 1) := by
    simp [unitLaw, intervalLaw, ProbabilityTheory.cond, Real.volume_Ioc]
  rw [hu]
  exact ae_restrict_mem measurableSet_Ioc

theorem ae_coupled (m : ℕ) (hc : 0 < c) (hc1 : c ≤ 1) :
    ∀ᵐ z ∂source m, Coupled c z := by
  have hg : ∀ᵐ z ∂source m, ∀ j, z.1 0 j ∈ Ioc (0:ℝ) 1 :=
    ae_all_iff.2 fun j => (gap_preserving j).quasiMeasurePreserving.ae unit_support
  have hl : ∀ᵐ z ∂source m, ∀ i, z.2 0 i ∈ Ioc (0:ℝ) 1 :=
    ae_all_iff.2 fun i => (local_preserving i).quasiMeasurePreserving.ae unit_support
  have ht : ∀ᵐ z ∂source m, ∀ i, tape c z i ∈ Ioc (0:ℝ) 1 :=
    ae_all_iff.2 fun i => ((measurePreserving_eval (fun _ : Fin m => unitLaw) i).comp
      (tape_preserving m hc hc1)).quasiMeasurePreserving.ae unit_support
  have ha : ∀ᵐ z ∂source m, GapAgrees 0 [c] z.1 (tape c z) :=
    almostSure_gapAgrees m [c] (valid_cap hc hc1)
  filter_upwards [hg, hl, ht, ha] with z hzg hzl hzt hza
  refine ⟨hzg, hzl, hzt, ?_⟩
  simpa only [flag, hazard, sub_zero, div_one] using hza.1

end

end KVReads.Li.Marks

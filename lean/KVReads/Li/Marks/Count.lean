module

public import KVReads.Li.Marks.Attempt

/-!
# Expected proposal count

The quantity integrated here is the count on the coupled product tape.
On the event of agreement it is exactly the size of the sparse proposal
set produced by a successful attempt.
-/

@[expose] public section

open MeasureTheory Set
open scoped ENNReal

namespace KVReads.Li.Marks

open SharedMarks ChargedAccuracy

noncomputable section

variable {m H : ℕ} {c : ℚ} {z : Seed m}

def proposed (c : ℚ) (i : Fin m) : Set (Seed m) := {z | tape c z i ≤ (c:ℝ)}

def count (c : ℚ) (z : Seed m) : ℝ≥0∞ :=
  ∑ i : Fin m, (proposed c i).indicator (fun _ => 1) z

theorem tape_eval (hc : 0 < c) (hc1 : c ≤ 1) (i : Fin m) :
    MeasurePreserving (fun z => tape c z i) (source m) (intervalLaw 0 1) :=
  (measurePreserving_eval (fun _ : Fin m => intervalLaw 0 1) i).comp
    (tape_preserving m hc hc1)

theorem proposed_measurable (hc : 0 < c) (hc1 : c ≤ 1) (i : Fin m) :
    MeasurableSet (proposed c i) :=
  (tape_eval hc hc1 i).measurable measurableSet_Iic

theorem count_measurable (m : ℕ) (hc : 0 < c) (hc1 : c ≤ 1) :
    Measurable (count (m:=m) c) :=
  Finset.measurable_fun_sum _ fun i _ =>
    measurable_const.indicator (proposed_measurable hc hc1 i)

theorem proposed_mass (hc : 0 < c) (hc1 : c ≤ 1) (i : Fin m) :
    source m (proposed c i) = ENNReal.ofReal (c:ℝ) := by
  have hp := unitHit_probability (p:=(c:ℝ)) (by exact_mod_cast hc.le) (by exact_mod_cast hc1)
  rw [measureReal_def] at hp
  change source m ((fun z => tape c z i) ⁻¹' Iic (c:ℝ)) = _
  rw [(tape_eval hc hc1 i).measure_preimage measurableSet_Iic.nullMeasurableSet]
  exact (ENNReal.ofReal_toReal (measure_ne_top _ _)).symm.trans (congrArg ENNReal.ofReal hp)

theorem expected_count (m : ℕ) (hc : 0 < c) (hc1 : c ≤ 1) :
    ∫⁻ z, count c z ∂source m = m * ENNReal.ofReal (c:ℝ) := by
  unfold count
  rw [lintegral_finsetSum _ (fun i _ => measurable_const.indicator
    (proposed_measurable hc hc1 i))]
  simp_rw [lintegral_indicator_const (proposed_measurable hc hc1 _) _, proposed_mass hc hc1]
  simp

theorem count_target (hz : Coupled c z) (cut : Fin m → Fin H → ℝ) :
    count c z = ((target c cut z).proposals.card : ℝ≥0∞) := by
  have h : (target c cut z).proposals = Finset.univ.filter fun i => tape c z i ≤ (c:ℝ) := by
    ext i
    simp [target_proposal hz]
  rw [h, ← Finset.sum_boole]
  refine Finset.sum_congr rfl fun i _ => ?_
  by_cases hcut : tape c z i ≤ (c:ℝ) <;> simp [proposed, Set.indicator, hcut]

end

end KVReads.Li.Marks

module

public import KVReads.Li.Reader.Completion

/-! # The probability of skipping every local comparison in a block

This event leaves all index costs in place. It does not remove any row
from the supplied window. On it, all attempts deliver zero local rows. -/

@[expose] public section

open MeasureTheory Set
open scoped ENNReal

namespace KVReads.Li

open SharedMarks ChargedAccuracy
open Halfspace (lookup precision)

variable {B m H b : ℕ}

noncomputable def emptyEvent (p : Plan B m H) (j : Fin B) : Set (Seeds B m) :=
  {z | ∀ i, (caps p.summary p.grid m j:ℝ) < complete (caps p.summary p.grid m) z (j,i)}

theorem empty_probability (p : Plan B m H) (j : Fin B) (hc : 0 < caps p.summary p.grid m j) :
    law B m (emptyEvent p j) = ENNReal.ofReal ((1 - (caps p.summary p.grid m j:ℝ))^m) := by
  let c := caps p.summary p.grid m j
  have hu : c ≤ 1 := Grid.cap_unit ..
  have hcu : (c:ℝ) ≤ 1 := by exact_mod_cast hu
  have hmiss : intervalLaw 0 1 (Iic (c:ℝ))ᶜ = ENNReal.ofReal (1-(c:ℝ)) := by
    have hreal : (intervalLaw 0 1).real (Iic (c:ℝ))ᶜ = 1-(c:ℝ) := by
      rw [measureReal_compl measurableSet_Iic, probReal_univ,
        unitHit_probability (by exact_mod_cast hc.le) hcu]
    rw [← hreal]
    exact (ENNReal.ofReal_toReal (measure_ne_top _ _)).symm
  let S := univ.pi (fun _ : Fin m => (Iic (c:ℝ))ᶜ)
  have hs : MeasurableSet S := MeasurableSet.univ_pi fun _ => measurableSet_Iic.compl
  have hp := (Marks.tape_preserving m hc hu).comp
    (measurePreserving_eval (fun _ : Fin B => Marks.source m) j)
  have he : emptyEvent p j = (fun z : Seeds B m => Marks.tape c (z j)) ⁻¹' S := by
    ext z
    simp [emptyEvent, complete, S, c]
  rw [he]
  refine (hp.measure_preimage hs.nullMeasurableSet).trans ?_
  change Measure.pi (fun _ : Fin m => intervalLaw 0 1) S = _
  unfold S
  rw [Measure.pi_pi]
  simp only [hmiss, Finset.prod_const, Finset.card_univ, Fintype.card_fin, c,
    ENNReal.ofReal_pow (sub_nonneg.mpr hcu)]

variable [NeZero B] [NeZero m] {db : Cache b B m} {Q : Queries H}
  {R : Window B m} {V : Values B m} {f : Policy H} {z : Seeds B m} {out : Receipt B m H}

theorem Completed.skipped (hr : Completed db Q R V f z out) (j : Fin B) :
    z ∈ emptyEvent (prepare db Q f) j ↔ (lookup out.samples j).proposals = ∅ := by
  rw [← hr.planned, Finset.eq_empty_iff_forall_notMem]
  simp only [emptyEvent, mem_ofPred_eq, complete, (hr.matched j).proposals, not_le]

theorem Completed.no_tests (hr : Completed db Q R V f z out) (j : Fin B)
    (he : z ∈ emptyEvent (prepare db Q f) j) (attempt : ℕ) :
    let p := prepare db Q f
    Marks.delivered (caps p.summary p.grid m j) (streams z j) attempt = 0 :=
  hr.access.empty j ((hr.skipped j).mp he) attempt

end KVReads.Li

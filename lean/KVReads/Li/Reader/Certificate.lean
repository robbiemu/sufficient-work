module

public import KVReads.Li.Reader.Counts
public import KVReads.Li.Cost.General

/-! # Certificate for a finite call

The expectations apply to the returned receipt, with an infinite bill
on divergence. The count and skip formulas apply to the block reports
before the window is removed. -/

@[expose] public section

open MeasureTheory
open scoped ENNReal

namespace KVReads.Li

open SharedMarks.ChargedAccuracy (tapeLaw)
open Halfspace (precision)

variable {b B m H : ℕ} [NeZero B] [NeZero m]

noncomputable section

def expectedWork (db : Cache b B m) (Q : Queries H) (R : Window B m)
    (V : Values B m) (f : Policy H) := ∫⁻ z, queryWork db Q R V f z ∂law B m

def expectedLines (db : Cache b B m) (Q : Queries H) (R : Window B m)
    (V : Values B m) (f : Policy H) := ∫⁻ z, queryLines db Q R V f z ∂law B m

def expectedProposals (db : Cache b B m) (Q : Queries H) (R : Window B m)
    (V : Values B m) (f : Policy H) := ∫⁻ z, queryProposals db Q R V f z ∂law B m

def bill (db : Cache b B m) (Q : Queries H) (R : Window B m) (f : Policy H) :=
  Cost.limit B m H b f.bits (addresses R).card (Cost.capTotal (prepare db Q f))

/-- Both policies buy the maxima before choosing one joint tape. -/
structure Certified (db : Cache b B m) (Q : Queries H) (R : Window B m)
    (V : Values B m) (f : Policy H) : Prop where
  ready : Ready db Q f (prepare db Q f)
  selection : Cost.Selection B m b (prepare db Q f).summary f
  oracle : Cost.OraclePaid (source db) Q (prepare db Q f).summary b f
  tape : let p := prepare db Q f
    MeasurePreserving (complete (caps p.summary p.grid m)) (law B m) (tapeLaw (Address B m))
  done : ∀ᵐ z ∂law B m, ∃ out, Completed db Q R V f z out
  skips : ∀ j, let p := prepare db Q f
    law B m (noneProposed db Q R V f j) =
      ENNReal.ofReal ((1 - (caps p.summary p.grid m j:ℝ))^m)
  proposals : expectedProposals db Q R V f =
    m * ENNReal.ofReal (Cost.capTotal (prepare db Q f))
  keys : (∫⁻ z, queryKeys db Q R V f z ∂law B m) ≤
    ((B*H + (addresses R).card:ℕ):ℝ≥0∞) + expectedProposals db Q R V f
  values : (∫⁻ z, queryValues db Q R V f z ∂law B m) ≤
    ((addresses R).card:ℝ≥0∞) + expectedProposals db Q R V f
  lines : expectedLines db Q R V f ≤ expectedWork db Q R V f
  work : expectedWork db Q R V f ≤ ENNReal.ofReal (bill db Q R f)

variable {db : Cache b B m} {Q : Queries H} {R : Window B m} {V : Values B m} {f : Policy H}

/-- The displayed bound (1), with a constant independent of all input
parameters other than the number of tests. -/
theorem Certified.polynomial (c : Certified db Q R V f) :
    expectedWork db Q R V f ≤ ENNReal.ofReal (Cost.generalFactor H *
      ((B:ℝ)*(m:ℝ)^Halfspace.alpha + B + (addresses R).card +
        (m:ℝ)^2 * Cost.capTotal (prepare db Q f)) *
      ((b + (B*m).size + f.bits + 1 : ℕ):ℝ)^20) := by
  refine c.work.trans (ENNReal.ofReal_le_ofReal ?_)
  have hc : 0 ≤ Cost.capTotal (prepare db Q f) := by
    apply Finset.sum_nonneg
    intro j _
    exact_mod_cast Grid.cap_nonneg (prepare db Q f).summary (prepare db Q f).grid (precision (B*m)) j
  exact Cost.general_power_le B m H b f.bits _ _ (NeZero.pos B) (NeZero.pos m) hc

theorem certified [NeZero H] (hk : ∀ a, Index.Fits b (source db a))
    (hq : ∀ h, Index.Fits b (Q h)) (hf : f.Valid) (R : Window B m) (V : Values B m) :
    Certified db Q R V f := by
  have hp := ready hk hq hf
  have ho := Cost.oracle_paid hk hq hp.sound hf
  have done := completion hk hq hp ho R V
  let p := prepare db Q f
  have hc : ∀ j, 0 < caps p.summary p.grid m j :=
    Grid.cap_pos hp.valid hp.sound.positive _
  have hu : ∀ j, caps p.summary p.grid m j ≤ 1 := fun j => Grid.cap_unit _ _ _ j
  refine ⟨hp, Cost.selection hp.sound hf b, ho, complete_preserving m hc hu, done,
    fun j => (observed_skip done j).trans (empty_probability p j (hc j)),
    (observed_proposals done).trans (proposal_integral hc), observed_keys done,
    observed_values done, lintegral_mono_ae ?_, (lintegral_mono_ae ?_).trans (Cost.expected hp R)⟩
  · filter_upwards [done] with z hz
    obtain ⟨out,h⟩ := hz
    exact h.bounds.1
  · filter_upwards [done] with z hz
    obtain ⟨out,h⟩ := hz
    exact h.bounds.2

end
end KVReads.Li

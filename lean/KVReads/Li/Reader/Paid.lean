module

public import KVReads.Li.Reader.Certificate

/-! # The guarantee for the paid level

The same returned record supplies the IDs and the emitted words. Pull
the simultaneous risk bound back through that record. The exceptional
event includes nonreturn and any inaccurate head in this call. -/

@[expose] public section

open MeasureTheory
open scoped ENNReal

namespace KVReads.Li

variable {b B m H : ℕ} [NeZero B] [NeZero m]

structure OneLevel (db : Cache b B m) (Q : Queries H) (R : Window B m)
    (V : Values B m) : Prop extends Certified db Q R V .paid where
  chosen : ∀ h, let p := prepare db Q .paid
    (p.threshold h:ℝ) = p.summary.bound m h / sampleBudget H
  range : ∀ h, let D := mass (scores (source db) Q) h
    D / (m * (sampleBudget H:ℝ)) ≤ ((prepare db Q .paid).threshold h:ℝ) ∧
      ((prepare db Q .paid).threshold h:ℝ) ≤ 2*D / sampleBudget H
  budget : Cost.capTotal (prepare db Q .paid) ≤ 1 + H * (sampleBudget H:ℝ)
  count : expectedProposals db Q R V .paid ≤ m * ENNReal.ofReal (1 + H * (sampleBudget H:ℝ))
  paid : ∀ W, (addresses R).card ≤ W →
    expectedWork db Q R V .paid ≤ ENNReal.ofReal (Cost.paidLimit B m H b W)
  accuracy : law B m (failure db Q R V) ≤ ENNReal.ofReal risk

variable {db : Cache b B m} {Q : Queries H} {R : Window B m} {V : Values B m}

theorem OneLevel.five_percent (h : OneLevel db Q R V) :
    law B m (failure db Q R V) < ENNReal.ofReal (1/20) := by
  exact h.accuracy.trans_lt ((ENNReal.ofReal_lt_ofReal_iff (by norm_num)).mpr risk_lt)

variable [NeZero H]

theorem Certified.simultaneous (c : Certified db Q R V .paid) :
    law B m (failure db Q R V) ≤ ENNReal.ofReal risk := by
  obtain ⟨bad, _, small, safe⟩ :=
    stream_safety c.ready.sound R V (tariffBits B m H b Policy.paid.bits)
  refine (measure_mono_ae ?_).trans small
  filter_upwards [c.done, safe] with z hz hs
  obtain ⟨out,hr⟩ := hz
  intro failed
  by_contra good
  apply failed
  refine ⟨out, hr.returns, ?_⟩
  have hm := hr.matched
  rw [hr.planned, c.ready.paid] at hm
  rw [hr.issued, hr.planned, c.ready.paid]
  exact hs good out.samples hm

theorem oneLevel (c : Certified db Q R V .paid) : OneLevel db Q R V := by
  have budget := c.ready.budget
  refine ⟨c, fun h => ?_, c.ready.range, budget, ?_, fun W hw => ?_, c.simultaneous⟩
  · dsimp only [Plan.threshold]
    rw [c.ready.paid, paid_value]
  · rw [c.proposals]
    exact mul_le_mul_right (ENNReal.ofReal_le_ofReal budget) _
  · exact c.work.trans (ENNReal.ofReal_le_ofReal (Cost.monotone budget hw B m H b 0))

end KVReads.Li

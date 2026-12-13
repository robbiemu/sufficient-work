module

public import KVReads.Li.Reader.Certificate

/-! # Replacing the stored grid by the user's input

The operational level stores two natural numbers. The reference below
compares with exactly the rational threshold the caller supplied. -/

@[expose] public section

open MeasureTheory

namespace KVReads.Li

variable {B m H b : ℕ} [NeZero B] [NeZero m]

structure Supplied (db : Cache b B m) (Q : Queries H) (R : Window B m) (V : Values B m)
    (t : Fin H → ℚ) : Prop extends Certified db Q R V (.supplied t) where
  requested : ∀ h, (prepare db Q (.supplied t)).threshold h = t h
  agreement : ∀ᵐ z ∂law B m, ∃ out,
    result db Q R V (.supplied t) z = some out ∧
      let u := complete (caps out.plan.summary out.plan.grid m) z
      (∀ h a, a ∈ out.ids h ↔ a ∉ addresses R ∧
        u a ≤ weights (scores (source db) Q) h a / (t h:ℝ)) ∧
      (∀ h, missed (scores (source db) Q) R out.plan.grid u out.ids h = 0)

theorem supplied {db : Cache b B m} {Q : Queries H} {R : Window B m} {V : Values B m}
    {t : Fin H → ℚ} (c : Certified db Q R V (.supplied t)) (ht : ∀ h, 0 < t h) :
    Supplied db Q R V t := by
  refine ⟨c, c.ready.requested ht, ?_⟩
  filter_upwards [c.done] with z hz
  obtain ⟨out,hr⟩ := hz
  refine ⟨out, hr.returns, fun h a => ?_, hr.zero_missed⟩
  have he : out.plan.threshold h = t h := by rw [hr.planned, c.ready.requested ht]
  rw [← he]
  exact hr.exact h a

end KVReads.Li

module

public import KVReads.Moments.Alternation.Witness
public import KVReads.Moments.Expected
public import KVReads.Moments.Interval

/-! The sharp normalized error of an exact-real attention decoder given the score multiset,
the actual maximum value norm, and all score–value moments through degree r. -/

@[expose] public section

namespace KVReads.Moments

open MeasureTheory
open scoped ENNReal

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]

theorem exists_hard_history [Nontrivial E] {r : ℕ} {a b t : ℝ}
    (A : Observation r a b E → E) (ht : 0 ≤ t) (htE : t < bestError r a b) :
    ∃ H : History a b E, 0 < H.scale ∧ t < normalizedLoss A H := by
  obtain ⟨e, he⟩ := exists_unit_direction (E := E)
  obtain ⟨H, _, hobs, hM, hgap⟩ := indistinguishable_pair e he ht htE
  exact exists_hard_history_of_pair A H hobs hM hgap

/-- Over arbitrary finite, nonempty histories one algorithm attains the stated bound, and every
algorithm exceeds every smaller nonnegative tolerance on some admissible history. -/
theorem sharpMinimax [Nontrivial E] (r : ℕ) (a b : ℝ) :
    (∃ A : Observation r a b E → E, ∀ H : History a b E, 0 < H.scale →
      normalizedLoss A H ≤ bestError r a b) ∧
    (∀ (A : Observation r a b E → E) (t : ℝ), 0 ≤ t → t < bestError r a b →
      ∃ H : History a b E, 0 < H.scale ∧ t < normalizedLoss A H) := by
  obtain ⟨c, hc⟩ := best_polynomial_estimator (E := E) r a b
  exact ⟨⟨polynomialEstimator c, hc⟩, fun A _ ht htE ↦ exists_hard_history A ht htE⟩

theorem sharpMinimax_isLeast [Nontrivial E] (r : ℕ) (a b : ℝ) :
    IsLeast {t : ℝ | 0 ≤ t ∧ ∃ A : Observation r a b E → E,
      ∀ H : History a b E, 0 < H.scale → normalizedLoss A H ≤ t} (bestError r a b) :=
  sharpMinimax_isLeast_of_hard_history r a b (fun A _ ht htE ↦ exists_hard_history A ht htE)

theorem expected_lower_bound [Nontrivial E] [MeasurableSpace E] [BorelSpace E]
    {r : ℕ} {a b t : ℝ} (R : Observation r a b E → ProbabilityMeasure E)
    (ht : 0 ≤ t) (htE : t < bestError r a b) :
    ∃ H : History a b E, 0 < H.scale ∧ ENNReal.ofReal t < expectedLoss R H := by
  obtain ⟨e, he⟩ := exists_unit_direction (E := E)
  obtain ⟨H, _, hobs, hM, hgap⟩ := indistinguishable_pair e he ht htE
  exact expected_lower_bound_of_pair R ht H hobs hM hgap

end KVReads.Moments

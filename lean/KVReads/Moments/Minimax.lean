module

public import KVReads.Moments.Expected
public import KVReads.Moments.Interval

/-! The sharp normalized error of an exact-real attention decoder given the score multiset,
the actual maximum value norm, and all score–value moments through degree r. -/

@[expose] public section

namespace KVReads.Moments

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]

/-- Some polynomial estimator achieves the minimum uniform relative approximation error. -/
theorem best_polynomial_estimator (r : ℕ) (a b : ℝ) :
    ∃ c : Coeff r, ∀ H : History a b E, 0 < H.scale →
      normalizedLoss (polynomialEstimator c) H ≤ bestError r a b := by
  obtain ⟨c, hc⟩ := (bestError_isLeast r a b).1
  exact ⟨c, fun H hM ↦ (polynomialEstimator_le c H hM).trans_eq hc⟩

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
      ∀ H : History a b E, 0 < H.scale → normalizedLoss A H ≤ t} (bestError r a b) := by
  obtain ⟨upper, lower⟩ := sharpMinimax (E := E) r a b
  refine ⟨⟨bestError_nonneg, upper⟩, ?_⟩
  rintro t ⟨ht, A, hA⟩
  by_contra! hsmall
  obtain ⟨H, hM, hgap⟩ := lower A t ht hsmall
  exact hgap.not_ge (hA H hM)

end KVReads.Moments

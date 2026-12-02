module

public import KVReads.Moments.Expected
public import KVReads.Moments.Replication
public import KVReads.Research.ScoreFeatures.GridWitness

/-! A finite-dimensional duality route to the mixed-moment lower bound.
The grid construction is available for studying other collections of score features. -/

@[expose] public section

namespace KVReads.Research.ScoreFeatures

open KVReads.Moments MeasureTheory
open scoped ENNReal

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]

theorem indistinguishable_pair {r : ℕ} {a b t : ℝ} (e : E) (he : ‖e‖ = 1)
    (ht : 0 ≤ t) (htE : t < bestError r a b) :
    ∃ H : History a b E, (∀ j : Fin (r + 1), H.moment j = 0) ∧
      H.opposite.observe r = H.observe r ∧ 0 < H.scale ∧ t < ‖H.output‖ / H.scale := by
  obtain ⟨S, w, hnull, hmass, hsum⟩ := exists_grid_weights ht htE
  exact indistinguishable_pair_of_weights e he ht Subtype.val w hnull
    ((mul_le_of_le_one_right ht hmass).trans_lt hsum)

theorem sharpMinimax_isLeast [Nontrivial E] (r : ℕ) (a b : ℝ) :
    IsLeast {t : ℝ | 0 ≤ t ∧ ∃ A : Observation r a b E → E,
      ∀ H : History a b E, 0 < H.scale → normalizedLoss A H ≤ t} (bestError r a b) := by
  apply sharpMinimax_isLeast_of_hard_history
  intro A t ht htE
  obtain ⟨e, he⟩ := exists_unit_direction (E := E)
  obtain ⟨H, _, hobs, hM, hgap⟩ := indistinguishable_pair e he ht htE
  exact exists_hard_history_of_pair A H hobs hM hgap

theorem expected_lower_bound [Nontrivial E] [MeasurableSpace E] [BorelSpace E]
    {r : ℕ} {a b t : ℝ} (R : Observation r a b E → ProbabilityMeasure E)
    (ht : 0 ≤ t) (htE : t < bestError r a b) :
    ∃ H : History a b E, 0 < H.scale ∧ ENNReal.ofReal t < expectedLoss R H := by
  obtain ⟨e, he⟩ := exists_unit_direction (E := E)
  obtain ⟨H, _, hobs, hM, hgap⟩ := indistinguishable_pair e he ht htE
  exact expected_lower_bound_of_pair R ht H hobs hM hgap

end KVReads.Research.ScoreFeatures

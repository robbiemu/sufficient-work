module

public import ProbeLimits.Caps
public import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.NormNum

/-! The full-set rule is also sound for a direction target on its stated perfect-panel domain. -/

@[expose] public section

noncomputable section

namespace ProbeLimits

open scoped InnerProductSpace

variable {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]

/-- A missing direction counts as a failure. The two updates belong to the same full space. -/
def aligned (threshold : ℝ) (a b : V) : Prop :=
  a ≠ 0 ∧ b ≠ 0 ∧ threshold ≤ ⟪a, b⟫_ℝ / (‖a‖ * ‖b‖)

theorem aligned_self {threshold : ℝ} (h : threshold ≤ 1) {a : V} (ha : a ≠ 0) :
    aligned threshold a a := by
  refine ⟨ha, ha, ?_⟩
  rw [real_inner_self_eq_norm_sq, pow_two, div_self (mul_ne_zero
    (norm_ne_zero_iff.mpr ha) (norm_ne_zero_iff.mpr ha))]
  exact h

/-- Applies to either the raw top sum or its pool-centered counterpart on the fixed panel. -/
theorem direction_upper (rank : Ranking 16 48) (update : Finset (Fin 16 ⊕ Fin 48) → V)
    (definedOnPerfect : fullTop rank = headSet 16 48 → update (headSet 16 48) ≠ 0)
    (failure : ¬aligned (4 / 5) (update (headSet 16 48)) (update (fullTop rank))) :
    cleanRisk 16 46 (fun i o ↦ rank (.inr o) < rank (.inl i)) ≤ 1 / 24 := by
  apply exact_upper rank
  intro h
  rw [h] at failure
  exact failure (aligned_self (by norm_num) (definedOnPerfect h))

end ProbeLimits

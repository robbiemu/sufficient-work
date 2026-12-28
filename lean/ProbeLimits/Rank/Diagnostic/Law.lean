module

public import ProbeLimits.Rank.Upper
public import ProbeLimits.FullPanels.CleanRule

/-! The actual law of the two independent weighted subsets, as a probability measure. -/

@[expose] public section

noncomputable section

namespace ProbeLimits.Rank.Diagnostic

open Finset MeasureTheory

open scoped ENNReal

attribute [local irreducible] draws halfMass drawWeight

@[instance_reducible] def sampleSpace : MeasurableSpace Draw := ⊤
attribute [local instance] sampleSpace

def weighted (s : Finset Draw) (w : Draw → ℕ) (n : ℕ) : Measure Draw :=
  (↑n : ℝ≥0∞)⁻¹ • ∑ d ∈ s, (↑(w d) : ℝ≥0∞) • Measure.dirac d

def law := weighted draws drawWeight (halfMass ^ 2)

private theorem tickets_for (s : Finset Draw) (w : Draw → ℕ) (n : ℕ)
    (e : Set Draw) [DecidablePred (· ∈ e)] :
    weighted s w n e =
      (↑(∑ d ∈ s.filter (· ∈ e), w d) : ℝ≥0∞) / ↑n := by
  rw [weighted,smul_apply,sum_apply,smul_eq_mul,div_eq_mul_inv,mul_comm,
    Nat.cast_sum,sum_filter]
  refine congrArg (· * (n : ℝ≥0∞)⁻¹) ?_
  refine sum_congr rfl fun d _ ↦ ?_
  rw [smul_apply,Measure.dirac_apply' d MeasurableSpace.measurableSet_top,smul_eq_mul]
  by_cases h : d ∈ e <;> simp [h]

private theorem tickets (e : Set Draw) [DecidablePred (· ∈ e)] :
    law e = (↑(∑ d ∈ draws.filter (· ∈ e), drawWeight d) : ℝ≥0∞) / ↑(halfMass ^ 2 : ℕ) :=
  tickets_for draws drawWeight (halfMass ^ 2) e

theorem probability : IsProbabilityMeasure law := by
  constructor
  rw [tickets,filter_true_of_mem (fun _ _ ↦ Set.mem_univ _),draw_mass]
  exact ENNReal.div_self (by exact_mod_cast (pow_ne_zero 2 halfMass_pos.ne')) (by simp)

theorem risk (e : Set Draw) (edges : Finset (Row × Row))
    (test : ∀ d ∈ draws, d ∈ e ↔ independent edges (positions d)) :
    law.real e = (rankRisk edges : ℝ) := by
  classical
  have eq : draws.filter (· ∈ e) = draws.filter (fun d ↦ independent edges (positions d)) :=
    filter_congr test
  rw [measureReal_def,tickets,eq,ENNReal.toReal_div,ENNReal.toReal_natCast,ENNReal.toReal_natCast,
    rankRisk, Rat.cast_div,Rat.cast_natCast,Rat.cast_natCast]
  rfl

end ProbeLimits.Rank.Diagnostic

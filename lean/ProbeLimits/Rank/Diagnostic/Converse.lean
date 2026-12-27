module

public import ProbeLimits.Rank.Diagnostic.Chart
public import ProbeLimits.FullPanels.Relabel

/-! Freeze the common public information before looking at any private random seed.
Relabeling commutes with all adaptive replies and preserves the distinct count. -/

@[expose] public section

noncomputable section

namespace ProbeLimits.Rank.Diagnostic

open Finset MeasureTheory

open FullPanels Neighbors

variable {Ω : Type*}
  {rule : RuleOn Ω (Fin 4) (Fin 2)} {b : ℕ}

def frozen (rule : RuleOn Ω (Fin 4) (Fin 2)) (seed : Ω) : Rank.Rule Gradient.Space :=
  FullPanels.rename labels (rule seed ((panel baseKey).observations readout))

theorem frozen_prob (slots : Row → ℕ)
    (same : (panel slots).observations readout = (panel baseKey).observations readout) :
    approval (frozen rule) (Gradient.bank slots) = approvals readout rule (panel slots) := by
  ext seed
  simp only [approval,approvals,Set.mem_ofPred_eq,same,frozen]
  exact (congrArg (· = true) (rename_run labels _ (Gradient.bank slots)).2).to_iff

variable [MeasurableSpace Ω] {μ : Measure Ω}

theorem frozen_cap (meets : Meets readout μ rule b) (bound : b < 14) (seed : Ω) :
    (Rank.queried (frozen rule seed) (Gradient.bank baseKey)).card ≤ 13 := by
  have cap := meets.capped (panel baseKey) (valid baseKey) seed
  rw [Rank.queried,frozen,(rename_run _ _ _).1,card_map]
  exact cap.trans (by omega)

theorem frozen_perfect [IsProbabilityMeasure μ] (meets : Meets readout μ rule b) :
    ∀ᵐ seed ∂μ, seed ∈ approval (frozen rule) (Gradient.bank baseKey) := by
  rw [frozen_prob baseKey rfl,ae_iff]
  apply (prob_compl_eq_zero_iff (meets.measurable _ (valid baseKey))).mpr
  exact (ENNReal.toReal_eq_one_iff _).mp (meets.perfect _ (valid baseKey) perfect)

theorem frozen_meas (meets : Meets readout μ rule b) (m : Finset Row) :
    MeasurableSet (approval (frozen rule) (Gradient.bank (movedKey m))) := by
  rw [frozen_prob _ (public_data m)]
  exact meets.measurable _ (valid _)

theorem frozen_safe (meets : Meets readout μ rule b) (m : Finset Row)
    (bad : kendall (Gradient.fullKey (Gradient.bank (movedKey m))) < 1/2) :
    μ.real (approval (frozen rule) (Gradient.bank (movedKey m))) ≤ 1/20 := by
  rw [frozen_prob _ (public_data m)]
  apply meets.safe _ (valid _)
  rw [marked_tau]
  exact bad

end ProbeLimits.Rank.Diagnostic

module

public import ProbeLimits.Rank.Adaptive
public import ProbeLimits.Rank.Panel
public import ProbeLimits.Rank.Upper
public import ProbeLimits.Rank.Bound.Assembly
public import ProbeLimits.Rank.LowerProof
import Mathlib.Tactic.NormNum

/-! The sharp known-order Kendall cap. The adversarial histogram minimum and both
upper recurrences are proved on the specified integer weights. -/

@[expose] public section

namespace ProbeLimits.Rank

open Finset MeasureTheory

attribute [local irreducible] inversions draws rankRisk

theorem risk_constants :
    (496927925 / 10000000000 : ℚ) < 1/20 ∧
      (1/20 : ℝ) < 231449819300 / 4611371862904 := by norm_num

section

variable {Seed : Type*} [MeasurableSpace Seed] (μ : Measure Seed) [IsProbabilityMeasure μ]

/-- At cap thirteen, one fixed four-dimensional bank fails the Kendall target and
receives the displayed approval probability. The cap and compulsory approval are
needed only on the perfect base bank. Each oracle reply is the entire candidate row.
`Gradient.observations` gives the common projections, norms and unmarked replies. -/
theorem thirteen_lower (trees : Seed → Rule Gradient.Space)
    (cap : ∀ seed, (queried (trees seed) (Gradient.bank baseKey)).card ≤ 13)
    (perfect : ∀ᵐ seed ∂μ, seed ∈ approval trees (Gradient.bank baseKey))
    (meas : ∀ m, MeasurableSet (approval trees (Gradient.bank (movedKey m)))) :
    ∃ marks, kendall (Gradient.fullKey (Gradient.bank (movedKey marks))) < 1/2 ∧
      (231449819300 / 4611371862904 : ℝ) ≤ μ.real (approval trees (Gradient.bank (movedKey marks))) := by
  obtain ⟨marks, bad, risk⟩ := fixed_bad_panel μ lowerCensus trees (Gradient.bank baseKey)
    (fun m ↦ Gradient.bank (movedKey m)) (fun m ↦ (Gradient.observations m).2.2) cap perfect meas
  exact ⟨marks, by simpa only [kendall, Gradient.marked_inversions] using bad, risk⟩

/-- Fourteen independent-half probes suffice by the two recurrences.
Every adaptive thirteen-probe rule with the perfect-order promise fails the same
per-panel risk limit, including rules that see the common projections and norms. -/
theorem known_order_cap
    (trees : Seed → Rule Gradient.Space)
    (cap : ∀ seed, (queried (trees seed) (Gradient.bank baseKey)).card ≤ 13)
    (perfect : ∀ᵐ seed ∂μ, seed ∈ approval trees (Gradient.bank baseKey))
    (meas : ∀ m, MeasurableSet (approval trees (Gradient.bank (movedKey m)))) :
    (∀ draw ∈ draws, (positions draw).card = 14 ∧ (positions draw)ᶜ.card = 50) ∧
    rankRisk (inversions (Equiv.refl Row)) = 1 ∧
    (∀ rank : Equiv.Perm Row, kendall rank < 1/2 → rankRisk (inversions rank) ≤ 1/20) ∧
    ∃ marks, kendall (Gradient.fullKey (Gradient.bank (movedKey marks))) < 1/2 ∧
      (1/20 : ℝ) < μ.real (approval trees (Gradient.bank (movedKey marks))) := by
  obtain ⟨marks, bad, risk⟩ := thirteen_lower μ trees cap perfect meas
  exact ⟨fun draw hd ↦ sample_card (draw := draw) hd, perfect_rank_risk,
    fun rank hb ↦ (fourteen_upper Bound.upperCertificate rank hb).trans risk_constants.1.le,
    marks, bad, risk_constants.2.trans_le risk⟩

end

end ProbeLimits.Rank

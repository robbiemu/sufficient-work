module

public import SharedAxes.Endpoint.Equality
public import SharedAxes.ConditionalModes
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! The private-basis criterion survives mixing, with a uniform positive gap
when the private Grams fail to commute. -/

@[expose] public section

noncomputable section

namespace SharedAxes.Endpoint

open Matrix Finset

variable {m n k : ℕ}

open MeasureTheory Filter

variable {a b : ℕ} {A : Matrix (Fin m) (Fin k) ℝ}
  {B : Matrix (Fin k) (Fin a) ℝ} {D : Matrix (Fin k) (Fin b) ℝ}
  {Ω : Type*} [MeasurableSpace Ω] (μ : Measure Ω) [IsProbabilityMeasure μ]

private theorem average_at_floor (π : Ω → Policy A B D) (hf : Integrable (fun w ↦ (π w).lossOne) μ)
    (hg : Integrable (fun w ↦ (π w).lossTwo) μ)
    (he : (∫ w, (π w).lossTwo ∂μ) = nuclearFloor (A*D)) {c : ℝ}
    (hc : ∀ ρ : Policy A B D, ρ.lossTwo = nuclearFloor (A*D) → c ≤ ρ.lossOne) :
    c ≤ ∫ w, (π w).lossOne ∂μ := by
  have h := equal_floor_ae μ hg _ (fun w ↦ (π w).lower_bounds.2) he
  have l : (fun _ : Ω ↦ c) ≤ᵐ[μ] (fun w ↦ (π w).lossOne) := h.mono (fun w hw ↦ hc _ hw)
  simpa using integral_mono_ae (integrable_const _) hf l

theorem conditional_lower (π : Ω → Policy A B D) (hf : Integrable (fun w ↦ (π w).lossOne) μ)
    (hg : Integrable (fun w ↦ (π w).lossTwo) μ)
    (he : (∫ w, (π w).lossTwo ∂μ) = nuclearFloor (A*D)) :
    lower (A*B) (A*D) ≤ ∫ w, (π w).lossOne ∂μ :=
  average_at_floor μ π hf hg he fixed_lower

theorem conditional_gap (h : ¬ Compatible (A*B) (A*D)) :
    ∃ ε : ℝ, 0 < ε ∧ ∀ π : Ω → Policy A B D, Integrable (fun w ↦ (π w).lossOne) μ →
      Integrable (fun w ↦ (π w).lossTwo) μ →
      (∫ w, (π w).lossTwo ∂μ) = nuclearFloor (A*D) →
      lower (A*B) (A*D) + ε ≤ ∫ w, (π w).lossOne ∂μ := by
  obtain ⟨ε,hε,hbound⟩ := fixed_gap h
  exact ⟨ε,hε,fun π hf hg he ↦ average_at_floor μ π hf hg he hbound⟩

theorem conditional_iff (hB : Contraction (A*B)) (hD : Contraction (A*D)) :
    (∃ π : Ω → Policy A B D, Integrable (fun w ↦ (π w).lossOne) μ ∧
      Integrable (fun w ↦ (π w).lossTwo) μ ∧ (∫ w, (π w).lossTwo ∂μ) = nuclearFloor (A*D) ∧
      (∫ w, (π w).lossOne ∂μ) = lower (A*B) (A*D)) ↔ Compatible (A*B) (A*D) := by
  constructor
  · rintro ⟨π,hf,hg,h₂,h₁⟩
    by_contra h
    obtain ⟨ε,hε,hs⟩ := conditional_gap μ h
    linarith only [hε,h₁,hs π hf hg h₂]
  · intro h
    obtain ⟨π,h₂,h₁⟩ := matching_lift hB hD h
    exact ⟨fun _ ↦ π,integrable_const _,integrable_const _,by simpa using h₂,by simpa using h₁⟩

end SharedAxes.Endpoint

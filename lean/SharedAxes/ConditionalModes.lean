module

public import SharedAxes.Attainment
public import Mathlib.MeasureTheory.Integral.Bochner.Basic

/-! General probability laws on modes. Each mode specifies a fixed-axis admissible policy.
Only its two conditional losses need to be integrable functions of the mode. -/

@[expose] public section

namespace SharedAxes

open Matrix MeasureTheory Filter

variable {m k a b : ℕ} {Ω : Type*} [MeasurableSpace Ω] (μ : Measure Ω) [IsProbabilityMeasure μ]
variable {A : Matrix (Fin m) (Fin k) ℝ} {B : Matrix (Fin k) (Fin a) ℝ}
    {D : Matrix (Fin k) (Fin b) ℝ}

theorem conditional_mixture_lower_bounds (π : Ω → Policy A B D)
    (hf : Integrable (fun w ↦ (π w).lossOne) μ) (hg : Integrable (fun w ↦ (π w).lossTwo) μ) :
    nuclearFloor (A * B) ≤ ∫ w, (π w).lossOne ∂μ ∧
      nuclearFloor (A * D) ≤ ∫ w, (π w).lossTwo ∂μ := by
  constructor
  · simpa using integral_mono (integrable_const _) hf (fun w ↦ (π w).lower_bounds.1)
  · simpa using integral_mono (integrable_const _) hg (fun w ↦ (π w).lower_bounds.2)

theorem equal_floor_ae {f : Ω → ℝ} (hf : Integrable f μ) (c : ℝ)
    (hfloor : ∀ w, c ≤ f w) (he : ∫ w, f w ∂μ = c) : ∀ᵐ w ∂μ, f w = c := by
  have hh : (fun _ : Ω ↦ c) =ᵐ[μ] f :=
    (integral_eq_iff_of_ae_le (integrable_const c) hf (Eventually.of_forall hfloor)).mp
      (by simpa using he.symm)
  exact hh.symm

/-- Averaging over an arbitrary probability law on admissible modes preserves the criterion.
Equality puts almost every mode on each individual minimum. -/
theorem conditional_mixture_floors_iff (hB : Contraction (A * B)) (hD : Contraction (A * D)) :
    (∃ π : Ω → Policy A B D, Integrable (fun w ↦ (π w).lossOne) μ ∧
      Integrable (fun w ↦ (π w).lossTwo) μ ∧
      (∫ w, (π w).lossOne ∂μ) = nuclearFloor (A * B) ∧
      (∫ w, (π w).lossTwo ∂μ) = nuclearFloor (A * D)) ↔ Commute (gram (A * B)) (gram (A * D)) := by
  constructor
  · rintro ⟨π, hf, hg, h₁, h₂⟩
    have e₁ := equal_floor_ae μ hf _ (fun w ↦ (π w).lower_bounds.1) h₁
    have e₂ := equal_floor_ae μ hg _ (fun w ↦ (π w).lower_bounds.2) h₂
    obtain ⟨w, h₁', h₂'⟩ := (e₁.and e₂).exists
    exact (π w).commute_of_attains h₁' h₂'
  · intro hc
    obtain ⟨π, h₁, h₂⟩ := (simultaneous_floors_iff A B D hB hD).mpr hc
    exact ⟨fun _ ↦ π, integrable_const _, integrable_const _, by simpa using h₁, by simpa using h₂⟩

end SharedAxes

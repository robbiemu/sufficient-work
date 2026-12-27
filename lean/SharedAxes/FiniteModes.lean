module

public import SharedAxes.Attainment

/-! A finite law may select the axes and gauge before the ternary draws. The product means
and all range restrictions are imposed separately in each selected policy. -/

@[expose] public section

namespace SharedAxes

open Matrix GaugeFloors.Stochastic

variable {m k a b : ℕ} {Ω : Type*} [Fintype Ω]
variable {A : Matrix (Fin m) (Fin k) ℝ} {B : Matrix (Fin k) (Fin a) ℝ}
    {D : Matrix (Fin k) (Fin b) ℝ}

theorem finite_mixture_lower_bounds (μ : Law Ω) (π : Ω → Policy A B D) :
    nuclearFloor (A * B) ≤ μ.expect (fun t ↦ (π t).lossOne) ∧
      nuclearFloor (A * D) ≤ μ.expect (fun t ↦ (π t).lossTwo) := by
  constructor
  · simpa only [μ.expect_const] using μ.expect_mono (fun t ↦ (π t).lower_bounds.1)
  · simpa only [μ.expect_const] using μ.expect_mono (fun t ↦ (π t).lower_bounds.2)

private theorem equality_at_positive_atom (μ : Law Ω) (f : Ω → ℝ) (c : ℝ)
    (hf : ∀ t, c ≤ f t) (he : μ.expect f = c) (t : Ω) (ht : 0 < μ.mass t) : f t = c := by
  have hh := (μ.expect_const c).trans he.symm
  have hterm := (Finset.sum_eq_sum_iff_of_le fun w _ ↦ mul_le_mul_of_nonneg_left
    (hf w) (μ.nonneg w)).mp hh t (Finset.mem_univ t)
  exact (mul_left_cancel₀ ht.ne' hterm).symm

/-- The same equivalence holds when a finite public mode selects the conditional policy. -/
theorem finite_mixture_floors_iff (μ : Law Ω) (hB : Contraction (A * B))
    (hD : Contraction (A * D)) :
    (∃ π : Ω → Policy A B D, μ.expect (fun t ↦ (π t).lossOne) = nuclearFloor (A * B) ∧
      μ.expect (fun t ↦ (π t).lossTwo) = nuclearFloor (A * D)) ↔ Commute (gram (A * B)) (gram (A * D)) := by
  constructor
  · rintro ⟨π, h₁, h₂⟩
    have hp : ∃ t, 0 < μ.mass t := by
      by_contra! hn
      have hz (t : Ω) := le_antisymm (hn t) (μ.nonneg t)
      have ht := μ.total
      simp [hz] at ht
    obtain ⟨t, ht⟩ := hp
    exact (π t).commute_of_attains
      (equality_at_positive_atom μ _ _ (fun w ↦ (π w).lower_bounds.1) h₁ t ht)
      (equality_at_positive_atom μ _ _ (fun w ↦ (π w).lower_bounds.2) h₂ t ht)
  · intro hc
    obtain ⟨π, h₁, h₂⟩ := (simultaneous_floors_iff A B D hB hD).mpr hc
    exact ⟨fun _ ↦ π, (μ.expect_const _).trans h₁, (μ.expect_const _).trans h₂⟩

end SharedAxes

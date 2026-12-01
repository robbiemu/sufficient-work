module

public import KVReads.AttentionRefinement.SpectralEnclosure

/-! Executable verification for exact rational witnesses and soundness after embedding
their entries in the reals. Floating-point entry and row-sum error analysis is external. -/

@[expose] public section

open Matrix
open scoped BigOperators

namespace KVReads.AttentionRefinement

variable {D T : Type*} [Fintype D] [DecidableEq D]

/-- Recompute the entry errors and residual row sums in exact rational arithmetic.
`G` is the true matrix for this check and may be computed by `weightedGram`. -/
def checkSpectralWitness (G estimate L : Matrix D D ℚ) (α η rowCap : ℚ) : Bool :=
  decide (estimate.IsSymm ∧
    (∀ j k, |G j k - estimate j k| ≤ η) ∧
    (∀ j, ∑ k, |gramDefect estimate L α j k| ≤ rowCap))

theorem ratCast_gramDefect (estimate L : Matrix D D ℚ) (α : ℚ) (j k : D) :
    (↑(gramDefect estimate L α j k) : ℝ) =
      gramDefect (estimate.map (↑)) (L.map (↑)) (α : ℝ) j k := by
  simp [gramDefect, Matrix.mul_apply, Matrix.one_apply, apply_ite Rat.cast]

/-- The exact witness check certifies a real Rayleigh bound for a symmetric true matrix. -/
theorem checkSpectralWitness_sound (G estimate L : Matrix D D ℚ) (α η rowCap : ℚ)
    (hG : (G.map ((↑) : ℚ → ℝ)).IsHermitian)
    (ok : checkSpectralWitness G estimate L α η rowCap = true) :
    RayleighUpper (G.map (↑)) ((α : ℝ) + rowCap + Fintype.card D * η) := by
  unfold checkSpectralWitness at ok
  obtain ⟨hs, he, hr⟩ := of_decide_eq_true ok
  have hs' : (estimate.map ((↑) : ℚ → ℝ)).IsHermitian := by
    apply Matrix.IsHermitian.ext
    intro j k
    simp [hs.apply j k]
  apply rayleighUpper_of_gramDefect (L.map ((↑) : ℚ → ℝ)) hG hs' α η rowCap
  · intro j k
    change |(↑(G j k) : ℝ) - ↑(estimate j k)| ≤ ↑η
    exact_mod_cast he j k
  · intro j
    simp_rw [← ratCast_gramDefect]
    exact_mod_cast hr j

variable [Fintype T]

omit [Fintype D] [DecidableEq D] in
theorem ratCast_weightedGram (ρ : T → ℚ) (d : T → D → ℚ) :
    (weightedGram ρ d).map ((↑) : ℚ → ℝ) =
      weightedGram (fun i ↦ (ρ i : ℝ)) (fun i j ↦ (d i j : ℝ)) := by
  ext j k
  simp [weightedGram_apply]

/-- Instantiating the checker with the computed Gram establishes its symmetry
internally and transfers the bound to the corresponding real row data. -/
theorem checked_weightedGram_rayleighUpper (ρ : T → ℚ) (d : T → D → ℚ)
    (estimate L : Matrix D D ℚ) (α η rowCap : ℚ)
    (ok : checkSpectralWitness (weightedGram ρ d) estimate L α η rowCap = true) :
    RayleighUpper (weightedGram (fun i ↦ (ρ i : ℝ)) (fun i j ↦ (d i j : ℝ)))
      ((α : ℝ) + rowCap + Fintype.card D * η) := by
  rw [← ratCast_weightedGram]
  apply checkSpectralWitness_sound _ estimate L α η rowCap _ ok
  rw [ratCast_weightedGram]
  exact weightedGram_isHermitian _ _

end KVReads.AttentionRefinement

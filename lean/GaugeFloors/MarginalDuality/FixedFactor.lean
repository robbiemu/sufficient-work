module

public import GaugeFloors.MarginalDuality
import Mathlib.Tactic.NormNum

/-! A fixed-factor dual is feasible on every admissible pair of adjacent code
matrices. The competing joint laws may use different finite atom types. -/

@[expose] public section

namespace GaugeFloors.Stochastic

open scoped BigOperators

abbrev FactorEntry := (Fin 2 × Fin 2) ⊕ (Fin 2 × Fin 2)

/-- Absolute code value is the indicator of the nonzero endpoint. Its sign is
already fixed by the corresponding real coefficient. -/
noncomputable def endpointIndicator (A B : Plane ℤ) : FactorEntry → ℝ
  | .inl (i, j) => |(A i j : ℝ)|
  | .inr (i, j) => |(B i j : ℝ)|

noncomputable def endpointMarginal (X Y : Plane ℝ) : FactorEntry → ℝ
  | .inl (i, j) => |clip (X i j)|
  | .inr (i, j) => |clip (Y i j)|

private theorem Rounding.expect_endpointIndicator {Ω m n : Type*} [Fintype Ω]
    {μ : Law Ω} {X : Matrix m n ℝ} (U : Rounding μ X) (i : m) (j : n) :
    μ.expect (fun a ↦ |(U.code a i j : ℝ)|) = |clip (X i j)| := by
  by_cases hx : 0 ≤ X i j
  · have hclip : 0 ≤ clip (X i j) := le_min (by norm_num) (hx.trans (le_max_right _ _))
    have hcode a : 0 ≤ (U.code a i j : ℝ) := by
      rcases U.adjacent a i j with h | ⟨h, _⟩ | ⟨_, h⟩
      · simp [h]
      · simp [h]
      · exact (not_lt_of_ge hx h).elim
    simp_rw [abs_of_nonneg (hcode _), abs_of_nonneg hclip]
    exact U.marginal i j
  · have hx' := lt_of_not_ge hx
    have hclip : clip (X i j) ≤ 0 := (min_le_right _ _).trans (max_le (by norm_num) hx'.le)
    have hcode a : (U.code a i j : ℝ) ≤ 0 := by
      rcases U.adjacent a i j with h | ⟨_, h⟩ | ⟨h, _⟩
      · simp [h]
      · exact (not_lt_of_ge hx'.le h).elim
      · norm_num [h]
    simp_rw [abs_of_nonpos (hcode _), abs_of_nonpos hclip]
    simpa only [neg_one_mul, U.marginal] using
      μ.expect_smul (-1) (fun a ↦ (U.code a i j : ℝ))

/-- A code pair atom is admissible if each coefficient can only use zero or
its signed endpoint. Pairing factors is retained even when products agree. -/
def AdjacentCode (X : Plane ℝ) (A : Plane ℤ) : Prop :=
  ∀ i j, Adjacent (X i j) (A i j)

def fixedFactorRisks (K X Y : Plane ℝ) : Set ℝ :=
  {r | ∃ (Ω : Type) (_ : Fintype Ω) (μ : Law Ω)
      (U : Rounding μ X) (V : Rounding μ Y), coupledRisk K U V = r}

theorem fixed_factor_marginal_dual_lower_bound {Ω : Type*} [Fintype Ω]
    {K X Y : Plane ℝ} {μ : Law Ω} (U : Rounding μ X) (V : Rounding μ Y)
    (base : ℝ) (coeff : FactorEntry → ℝ)
    (hdual : ∀ A B, AdjacentCode X A → AdjacentCode Y B →
      base + ∑ e, coeff e * endpointIndicator A B e ≤ cost K A B) :
    base + ∑ e, coeff e * endpointMarginal X Y e ≤ coupledRisk K U V := by
  apply marginal_dual_lower_bound μ (fun e a ↦ endpointIndicator (U.code a) (V.code a) e)
    (endpointMarginal X Y) (fun a ↦ cost K (U.code a) (V.code a)) base coeff
  · rintro (⟨i, j⟩ | ⟨i, j⟩)
    · exact U.expect_endpointIndicator i j
    · exact V.expect_endpointIndicator i j
  · intro a
    exact hdual _ _ (U.adjacent a) (V.adjacent a)

/-- A single matching law and a dual valid on all adjacent code pairs certify
the minimum over every finite coupling of the two fixed real factors. -/
theorem fixed_factor_marginal_dual_certifies_minimum {Ω : Type} [Fintype Ω]
    {K X Y : Plane ℝ} {μ : Law Ω} (U : Rounding μ X) (V : Rounding μ Y)
    (base : ℝ) (coeff : FactorEntry → ℝ)
    (hdual : ∀ A B, AdjacentCode X A → AdjacentCode Y B →
      base + ∑ e, coeff e * endpointIndicator A B e ≤ cost K A B)
    (hmatch : coupledRisk K U V = base + ∑ e, coeff e * endpointMarginal X Y e) :
    IsLeast (fixedFactorRisks K X Y) (base + ∑ e, coeff e * endpointMarginal X Y e) := by
  refine ⟨⟨Ω, inferInstance, μ, U, V, hmatch⟩, ?_⟩
  rintro _ ⟨Ω', hΩ', μ', U', V', rfl⟩
  exact fixed_factor_marginal_dual_lower_bound U' V' base coeff hdual

end GaugeFloors.Stochastic

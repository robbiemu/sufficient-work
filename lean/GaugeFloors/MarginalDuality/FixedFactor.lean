module

public import GaugeFloors.MarginalDuality
import Mathlib.Tactic.NormNum

/-! A fixed-factor dual is feasible on every admissible pair of adjacent code
matrices. The competing joint laws may use different finite atom types. -/

@[expose] public section

namespace GaugeFloors.Stochastic

open scoped BigOperators

abbrev FactorEntry (m k n : Type*) := (m × k) ⊕ (k × n)

variable {m k n : Type*}

/-- Absolute code value is the indicator of the nonzero endpoint. Its sign is
already fixed by the corresponding real coefficient. -/
noncomputable def endpointIndicator (A : Matrix m k ℤ) (B : Matrix k n ℤ) :
    FactorEntry m k n → ℝ
  | .inl (i, j) => |(A i j : ℝ)|
  | .inr (i, j) => |(B i j : ℝ)|

noncomputable def endpointMarginal (X : Matrix m k ℝ) (Y : Matrix k n ℝ) :
    FactorEntry m k n → ℝ
  | .inl (i, j) => |clip (X i j)|
  | .inr (i, j) => |clip (Y i j)|

private theorem Rounding.expect_endpointIndicator {Ω : Type*} [Fintype Ω]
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

/-- A coefficient with saturated marginal uses its signed endpoint on every
positive-mass atom. The zero alternative has zero mass. -/
theorem Rounding.abs_endpoint_one_of_positive_mass {Ω : Type*} [Fintype Ω]
    {μ : Law Ω} {X : Matrix m n ℝ} (U : Rounding μ X)
    (i : m) (j : n) {a : Ω} (ha : 0 < μ.mass a)
    (hx : |clip (X i j)| = 1) : |(U.code a i j : ℝ)| = 1 := by
  have hunit (b : Ω) : |(U.code b i j : ℝ)| ≤ 1 := by
    rcases U.adjacent b i j with h | ⟨h, _⟩ | ⟨h, _⟩ <;> norm_num [h]
  let omitted : Ω → ℝ := fun b ↦ μ.mass b * (1 - |(U.code b i j : ℝ)|)
  have hnonneg (b : Ω) : 0 ≤ omitted b := mul_nonneg (μ.nonneg b) (sub_nonneg.mpr (hunit b))
  have hzero : ∑ b, omitted b = 0 := by
    simp only [omitted, mul_sub, mul_one, Finset.sum_sub_distrib, μ.total]
    change 1 - μ.expect (fun b ↦ |(U.code b i j : ℝ)|) = 0
    rw [U.expect_endpointIndicator, hx, sub_self]
  have hle : omitted a ≤ ∑ b, omitted b := Finset.single_le_sum
    (fun b _ ↦ hnonneg b) (Finset.mem_univ a)
  rw [hzero] at hle
  have he : omitted a = 0 := le_antisymm hle (hnonneg a)
  exact (sub_eq_zero.mp ((mul_eq_zero.mp he).resolve_left ha.ne')).symm

/-- An admissible atom uses only adjacent codes, including the forced endpoint
at a saturated coefficient. Distinct pairs of code factors remain distinct
atoms even when their products agree. -/
def AdjacentCode (X : Matrix m n ℝ) (A : Matrix m n ℤ) : Prop :=
  ∀ i j, Adjacent (X i j) (A i j) ∧ (|clip (X i j)| = 1 → |(A i j : ℝ)| = 1)

theorem Rounding.adjacentCode_of_positive_mass {Ω : Type*} [Fintype Ω]
    {μ : Law Ω} {X : Matrix m n ℝ} (U : Rounding μ X) {a : Ω} (ha : 0 < μ.mass a) :
    AdjacentCode X (U.code a) :=
  fun i j ↦ ⟨U.adjacent a i j, U.abs_endpoint_one_of_positive_mass i j ha⟩

variable [Fintype m] [Fintype k] [Fintype n]

def fixedFactorRisks (K : Matrix m n ℝ) (X : Matrix m k ℝ) (Y : Matrix k n ℝ) : Set ℝ :=
  {r | ∃ (Ω : Type) (_ : Fintype Ω) (μ : Law Ω)
      (U : Rounding μ X) (V : Rounding μ Y), coupledRisk K U V = r}

theorem fixed_factor_marginal_dual_lower_bound {Ω : Type*} [Fintype Ω]
    {K : Matrix m n ℝ} {X : Matrix m k ℝ} {Y : Matrix k n ℝ} {μ : Law Ω}
    (U : Rounding μ X) (V : Rounding μ Y) (base : ℝ) (coeff : FactorEntry m k n → ℝ)
    (hdual : ∀ A B, AdjacentCode X A → AdjacentCode Y B →
      base + ∑ e, coeff e * endpointIndicator A B e ≤ cost K A B) :
    base + ∑ e, coeff e * endpointMarginal X Y e ≤ coupledRisk K U V := by
  apply marginal_dual_lower_bound_on_support μ (fun e a ↦ endpointIndicator (U.code a) (V.code a) e)
    (endpointMarginal X Y) (fun a ↦ cost K (U.code a) (V.code a)) base coeff
  · rintro (⟨i, j⟩ | ⟨i, j⟩)
    · exact U.expect_endpointIndicator i j
    · exact V.expect_endpointIndicator i j
  · intro a ha
    exact hdual _ _ (U.adjacentCode_of_positive_mass ha) (V.adjacentCode_of_positive_mass ha)

/-- A single matching law and a dual valid on all adjacent code pairs certify
the minimum over every finite coupling of the two fixed real factors. -/
theorem fixed_factor_marginal_dual_certifies_minimum {Ω : Type} [Fintype Ω]
    {K : Matrix m n ℝ} {X : Matrix m k ℝ} {Y : Matrix k n ℝ} {μ : Law Ω}
    (U : Rounding μ X) (V : Rounding μ Y) (base : ℝ) (coeff : FactorEntry m k n → ℝ)
    (hdual : ∀ A B, AdjacentCode X A → AdjacentCode Y B →
      base + ∑ e, coeff e * endpointIndicator A B e ≤ cost K A B)
    (hmatch : coupledRisk K U V = base + ∑ e, coeff e * endpointMarginal X Y e) :
    IsLeast (fixedFactorRisks K X Y) (base + ∑ e, coeff e * endpointMarginal X Y e) := by
  refine ⟨⟨Ω, inferInstance, μ, U, V, hmatch⟩, ?_⟩
  rintro _ ⟨Ω', hΩ', μ', U', V', rfl⟩
  exact fixed_factor_marginal_dual_lower_bound U' V' base coeff hdual

end GaugeFloors.Stochastic

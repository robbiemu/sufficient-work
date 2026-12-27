module

public import SharedAxes.Gap.Skew
public import SharedAxes.Gap.Excess
public import SharedAxes.ConditionalModes
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! The sharp lower bounds for fixed policies and arbitrary conditional mixtures.
All coefficients are independent of the mode. -/

@[expose] public section

noncomputable section

namespace SharedAxes.Gap

open Matrix Finset

variable {m n k : ℕ}

open MeasureTheory

variable [NeZero m]

def cost (C : Matrix (Fin m) (Fin n) ℝ) (D : Matrix (Fin m) (Fin k) ℝ) (x y : ℝ) :=
  op C * width D * (x-nuclearFloor C) + op D * width C * (y-nuclearFloor D)

variable {a b : ℕ} {A : Matrix (Fin m) (Fin k) ℝ} {B : Matrix (Fin k) (Fin a) ℝ}
  {D : Matrix (Fin k) (Fin b) ℝ}

theorem fixed_price (π : Policy A B D) :
    beta * nuclearNorm (bracket (gram (A*B)) (gram (A*D))) ≤ cost (A*B) (A*D) π.lossOne π.lossTwo ∧
    (2-Real.sqrt 2) * frobenius (bracket (gram (A*B)) (gram (A*D))) ≤
      cost (A*B) (A*D) π.lossOne π.lossTwo :=
  ⟨price_nuclear π,(skew_price _ _).trans (price_nuclear π)⟩

theorem conditional_price {Ω : Type*} [MeasurableSpace Ω] (μ : Measure Ω) [IsProbabilityMeasure μ]
    (π : Ω → Policy A B D) (hf : Integrable (fun w ↦ (π w).lossOne) μ)
    (hg : Integrable (fun w ↦ (π w).lossTwo) μ) :
    let u := cost (A*B) (A*D) (∫ w, (π w).lossOne ∂μ) (∫ w, (π w).lossTwo ∂μ)
    beta * nuclearNorm (bracket (gram (A*B)) (gram (A*D))) ≤ u ∧
      (2-Real.sqrt 2) * frobenius (bracket (gram (A*B)) (gram (A*D))) ≤ u := by
  let p := op (A*B) * width (A*D)
  let q := op (A*D) * width (A*B)
  have h₁ := hf.sub (integrable_const (nuclearFloor (A*B)))
  have h₂ := hg.sub (integrable_const (nuclearFloor (A*D)))
  have total : Integrable (fun w ↦ cost (A*B) (A*D) (π w).lossOne (π w).lossTwo) μ :=
    (h₁.const_mul p).add (h₂.const_mul q)
  have lower := integral_mono (integrable_const _) total (fun w ↦ (fixed_price (π w)).1)
  have split :
      (∫ w, cost (A*B) (A*D) (π w).lossOne (π w).lossTwo ∂μ) =
      (∫ w, p * ((π w).lossOne - nuclearFloor (A*B)) ∂μ) +
      (∫ w, q * ((π w).lossTwo - nuclearFloor (A*D)) ∂μ) :=
    integral_add (h₁.const_mul p) (h₂.const_mul q)
  rw [split, integral_const_mul p,integral_const_mul q,integral_sub hf (integrable_const _),
    integral_sub hg (integrable_const _)] at lower
  simp only [integral_const,probReal_univ,one_smul] at lower
  exact ⟨lower,(skew_price _ _).trans lower⟩

theorem coefficient_pos (C : Matrix (Fin m) (Fin a) ℝ) (E : Matrix (Fin m) (Fin b) ℝ)
    (h : ¬ Commute (gram C) (gram E)) : 0 < op C * width E := by
  apply mul_pos
  · refine (op_nn C).lt_of_ne fun hz ↦ h ?_
    rw [(op_zero_iff C).mp hz.symm]
    simp [gram,Commute,SemiconjBy]
  · refine (width_nn E).lt_of_ne fun hz ↦ h ?_
    have b := centered_gram E
    rw [← hz,zero_div] at b
    have he := sub_eq_zero.mp ((op_zero_iff _).mp (b.antisymm (op_nn _)))
    rw [he]
    simp [Commute,SemiconjBy]

/-- Rearranging the nuclear bound at an inclusive second-task budget. -/
theorem price_at_budget (C : Matrix (Fin m) (Fin a) ℝ) (E : Matrix (Fin m) (Fin b) ℝ)
    (h : ¬ Commute (gram C) (gram E)) {x y budget : ℝ}
    (hx : nuclearFloor C ≤ x) (hy : y ≤ budget)
    (hp : beta * nuclearNorm (bracket (gram C) (gram E)) ≤ cost C E x y) :
    nuclearFloor C +
      max (beta * nuclearNorm (bracket (gram C) (gram E)) - op E * width C * (budget - nuclearFloor E)) 0 /
      (op C * width E) ≤ x := by
  rw [← le_sub_iff_add_le',div_le_iff₀ (coefficient_pos C E h)]
  apply max_le
  · unfold cost at hp
    linarith only [hp,mul_le_mul_of_nonneg_left (sub_le_sub hy (le_refl (nuclearFloor E)))
      (mul_nonneg (op_nn E) (width_nn C))]
  · exact mul_nonneg (sub_nonneg.mpr hx) (coefficient_pos C E h).le

/-- The first-task bound obtained by spending the allowed second-task excess. -/
def atBudget (C : Matrix (Fin m) (Fin a) ℝ) (D : Matrix (Fin m) (Fin b) ℝ) (budget : ℝ) :=
  nuclearFloor C + max (beta * nuclearNorm (bracket (gram C) (gram D)) -
    op D * width C * (budget - nuclearFloor D)) 0 / (op C * width D)

theorem fixed_at_budget (h : ¬ Commute (gram (A*B)) (gram (A*D))) {budget : ℝ}
    (π : Policy A B D) (hb : π.lossTwo ≤ budget) : atBudget (A*B) (A*D) budget ≤ π.lossOne :=
  price_at_budget _ _ h π.lower_bounds.1 hb (fixed_price π).1

theorem conditional_at_budget (h : ¬ Commute (gram (A*B)) (gram (A*D))) {budget : ℝ}
    {Ω : Type*} [MeasurableSpace Ω] (μ : Measure Ω) [IsProbabilityMeasure μ]
    (π : Ω → Policy A B D) (hf : Integrable (fun w ↦ (π w).lossOne) μ)
    (hg : Integrable (fun w ↦ (π w).lossTwo) μ)
    (hb : (∫ w, (π w).lossTwo ∂μ) ≤ budget) :
    atBudget (A*B) (A*D) budget ≤ ∫ w, (π w).lossOne ∂μ :=
  price_at_budget _ _ h (conditional_mixture_lower_bounds μ π hf hg).1 hb
    (conditional_price μ π hf hg).1

end SharedAxes.Gap

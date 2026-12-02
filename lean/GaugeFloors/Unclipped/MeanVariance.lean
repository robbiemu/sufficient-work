module

public import GaugeFloors.EndpointCoupling.Bernoulli
import Mathlib.Algebra.BigOperators.Field
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-! Independent factor rounding preserves the product mean when clipping is inactive.
Integer-valued product entries give a sharp variance lower bound. -/

@[expose] public section

namespace GaugeFloors.Stochastic

open FixedGridQuantization
open scoped BigOperators

variable {Ω Λ I : Type*} [Fintype Ω] [Fintype Λ] [Fintype I]

noncomputable def Law.product (μ : Law Ω) (ν : Law Λ) : Law (Ω × Λ) where
  mass a := μ.mass a.1 * ν.mass a.2
  nonneg a := mul_nonneg (μ.nonneg _) (ν.nonneg _)
  total := by simp [Fintype.sum_prod_type, ← Finset.mul_sum, ν.total, μ.total]

theorem Law.expect_product (μ : Law Ω) (ν : Law Λ) (f : Ω × Λ → ℝ) :
    (μ.product ν).expect f = μ.expect (fun a ↦ ν.expect fun b ↦ f (a,b)) := by
  simp [Law.product, Law.expect, Fintype.sum_prod_type, Finset.mul_sum, mul_assoc]

theorem Law.expect_sum (μ : Law Ω) (f : I → Ω → ℝ) :
    μ.expect (fun a ↦ ∑ i, f i a) = ∑ i, μ.expect (f i) := by
  simp only [Law.expect, Finset.mul_sum]
  rw [Finset.sum_comm]

theorem Law.expect_mul_right (μ : Law Ω) (c : ℝ) (f : Ω → ℝ) :
    μ.expect (fun a ↦ f a * c) = μ.expect f * c := by
  calc
    _ = μ.expect (fun a ↦ c * f a) := by simp_rw [mul_comm]
    _ = _ := by rw [μ.expect_smul, mul_comm]

theorem Law.expect_product_mul (μ : Law Ω) (ν : Law Λ) (f : Ω → ℝ) (g : Λ → ℝ) :
    (μ.product ν).expect (fun ab ↦ f ab.1 * g ab.2) = μ.expect f * ν.expect g := by
  rw [μ.expect_product]
  simp_rw [ν.expect_smul]
  exact μ.expect_mul_right _ _

def UnitEntries {m n : Type*} (X : Matrix m n ℝ) : Prop :=
  ∀ i j, |X i j| ≤ 1

theorem clip_eq_of_unit {x : ℝ} (hx : |x| ≤ 1) : clip x = x := by
  obtain ⟨h₁,h₂⟩ := abs_le.mp hx
  rw [clip, max_eq_right h₁, min_eq_right h₂]

theorem independent_noClip_mean {m k n : Type*} [Fintype k]
    {X : Matrix m k ℝ} {Y : Matrix k n ℝ} (hX : UnitEntries X) (hY : UnitEntries Y)
    {μ : Law Ω} {ν : Law Λ} (U : Rounding μ X) (V : Rounding ν Y) (i : m) (j : n) :
    (μ.product ν).expect (fun ab ↦ ((U.code ab.1 * V.code ab.2) i j : ℝ)) = (X*Y) i j := by
  simp only [Matrix.mul_apply, Int.cast_sum, Int.cast_mul, Law.expect_sum]
  apply Finset.sum_congr rfl
  intro k _
  rw [μ.expect_product_mul ν (fun a ↦ (U.code a i k : ℝ)) (fun b ↦ (V.code b k j : ℝ)),
    U.marginal, V.marginal, clip_eq_of_unit (hX i k), clip_eq_of_unit (hY k j)]

private theorem integer_abs_le_sq (z : ℤ) : |(z : ℝ)| ≤ (z : ℝ)^2 := by
  by_cases h : z = 0
  · simp [h]
  · have ha : 1 ≤ |(z : ℝ)| := by
      rcases lt_or_gt_of_ne h with hz | hz
      · have he : (z : ℝ) ≤ -1 := by exact_mod_cast (show z ≤ -1 by omega)
        rw [abs_of_nonpos (by linarith : (z : ℝ) ≤ 0)]
        linarith
      · have he : (1 : ℝ) ≤ z := by exact_mod_cast (show 1 ≤ z by omega)
        exact he.trans (le_abs_self _)
    rw [← sq_abs]
    nlinarith only [mul_le_mul_of_nonneg_right ha (abs_nonneg (z : ℝ))]

theorem Law.integerCenteredMoment (μ : Law Ω) (z : Ω → ℤ) (m : ℝ)
    (hm : μ.expect (fun a ↦ (z a : ℝ)) = m) :
    μ.expect (fun a ↦ (m-(z a : ℝ))^2) = μ.expect (fun a ↦ (z a : ℝ)^2) - m^2 := by
  calc
    _ = μ.expect (fun a ↦ (z a : ℝ)^2 + (-(2*m)*(z a : ℝ)) + m^2) := by
      congr 1
      funext a
      ring
    _ = _ := by rw [μ.expect_add, μ.expect_add, μ.expect_const, μ.expect_smul, hm]; ring

theorem Law.integerCenteredMoment_lower (μ : Law Ω) (z : Ω → ℤ) (m : ℝ)
    (hm : μ.expect (fun a ↦ (z a : ℝ)) = m) :
    |m|-m^2 ≤ μ.expect (fun a ↦ (m-(z a : ℝ))^2) := by
  rw [μ.integerCenteredMoment z m hm]
  apply sub_le_sub_right
  have hp := μ.expect_mono (fun a ↦ (le_abs_self (z a : ℝ)).trans (integer_abs_le_sq (z a)))
  have hn := μ.expect_mono (fun a ↦ (neg_le_abs (z a : ℝ)).trans (integer_abs_le_sq (z a)))
  have hneg : μ.expect (fun a ↦ -(z a : ℝ)) = -m := by
    calc
      _ = μ.expect (fun a ↦ (-1 : ℝ)*(z a : ℝ)) := by
        congr 1
        funext a
        rw [neg_one_mul]
      _ = _ := by rw [μ.expect_smul, hm, neg_one_mul]
  rw [hm] at hp
  rw [hneg] at hn
  exact abs_le.mpr ⟨by linarith, hp⟩

noncomputable def independentMatrixRisk {m k n : Type*} [Fintype m] [Fintype k] [Fintype n]
    (K : Matrix m n ℝ) {X : Matrix m k ℝ} {Y : Matrix k n ℝ}
    {μ : Law Ω} {ν : Law Λ} (U : Rounding μ X) (V : Rounding ν Y) : ℝ :=
  (μ.product ν).expect (fun ab ↦ matrixLoss K ((U.code ab.1 * V.code ab.2).map Int.cast))

noncomputable def entrywiseVarianceFloor {m n : Type*} [Fintype m] [Fintype n]
    (K : Matrix m n ℝ) : ℝ :=
  ∑ i, ∑ j, (|K i j|-(K i j)^2)

theorem independent_noClip_risk_lower {m k n : Type*} [Fintype m] [Fintype k] [Fintype n]
    {X : Matrix m k ℝ} {Y : Matrix k n ℝ} (hX : UnitEntries X) (hY : UnitEntries Y)
    {μ : Law Ω} {ν : Law Λ} (U : Rounding μ X) (V : Rounding ν Y) :
    entrywiseVarianceFloor (X*Y) ≤ independentMatrixRisk (X*Y) U V := by
  simp only [entrywiseVarianceFloor, independentMatrixRisk, matrixLoss, Matrix.map_apply, Law.expect_sum]
  exact Finset.sum_le_sum fun i _ ↦ Finset.sum_le_sum fun j _ ↦
    (μ.product ν).integerCenteredMoment_lower (fun ab ↦ (U.code ab.1 * V.code ab.2) i j)
      ((X*Y) i j) (independent_noClip_mean hX hY U V i j)

end GaugeFloors.Stochastic

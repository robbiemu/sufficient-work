module

public import GaugeFloors.Unclipped.MeanVariance
public import GaugeFloors.EndpointCoupling
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum

/-! The fixed-axis clipping-free lower bound is attained by the identity factor
and finite adjacent rounding of the in-range target itself. -/

@[expose] public section

noncomputable section

namespace GaugeFloors.Stochastic

open FixedGridQuantization EndpointCoupling

variable {m n : Type*} [Fintype m] [DecidableEq m] [Fintype n] [DecidableEq n]

private def endpointSign (x : ℝ) : ℤ := if 0 < x then 1 else if x < 0 then -1 else 0

private theorem endpointSign_mul (x : ℝ) : (endpointSign x : ℝ)*|x| = x := by
  rcases lt_trichotomy x 0 with h | h | h
  · norm_num [endpointSign, h, not_lt_of_ge h.le, abs_of_neg h]
  · norm_num [h]
  · norm_num [endpointSign, h, not_lt_of_ge h.le, abs_of_pos h]

private theorem endpointSign_sq_mul (x : ℝ) : (endpointSign x : ℝ)^2 * |x| = |x| := by
  rcases lt_trichotomy x 0 with h | h | h
  · norm_num [endpointSign, h, not_lt_of_ge h.le]
  · norm_num [h]
  · norm_num [endpointSign, h, not_lt_of_ge h.le]

private theorem endpointSign_adjacent (x : ℝ) : Adjacent x (endpointSign x) := by
  rcases lt_trichotomy x 0 with h | rfl | h
  · simp [Adjacent, endpointSign, h, not_lt_of_ge h.le]
  · simp [Adjacent, endpointSign]
  · simp [Adjacent, endpointSign, h]

private def unitLaw : Law Unit where
  mass _ := 1
  nonneg _ := zero_le_one
  total := by simp

omit [Fintype m] in
private def identityRounding : Rounding unitLaw (1 : Matrix m m ℝ) where
  code _ := 1
  adjacent := by
    intro a i j
    by_cases h : i = j <;> simp [Matrix.one_apply, h, Adjacent]
  marginal := by
    intro i j
    rw [unitLaw.expect_const]
    by_cases h : i = j <;> simp [Matrix.one_apply, h, clip]

omit [Fintype m] [DecidableEq m] [Fintype n] [DecidableEq n] in
private theorem cube_probability (K : Matrix m n ℝ) (hK : UnitEntries K) (ij : m × n) :
    0 ≤ |K ij.1 ij.2| ∧ |K ij.1 ij.2| ≤ 1 := ⟨abs_nonneg _, hK _ _⟩

private def cubeProductLaw (K : Matrix m n ℝ) (hK : UnitEntries K) : Law (m × n → Bool) where
  mass a := productWeight (fun ij ↦ |K ij.1 ij.2|) a
  nonneg a := productWeight_nonneg _ (cube_probability K hK) a
  total := productWeight_sum _

private def cubeCode (K : Matrix m n ℝ) (a : m × n → Bool) : Matrix m n ℤ :=
  Matrix.of fun i j ↦ if a (i,j) then endpointSign (K i j) else 0

private theorem cubeCode_expect (K : Matrix m n ℝ) (hK : UnitEntries K) (i : m) (j : n) :
    (cubeProductLaw K hK).expect (fun a ↦ (cubeCode K a i j : ℝ)) = K i j := by
  let ν := cubeProductLaw K hK
  have hm : ν.expect (fun a ↦ bitWeight (a (i,j))) = |K i j| :=
    productWeight_marginal (fun ij : m × n ↦ |K ij.1 ij.2|) (i,j)
  calc
    _ = ν.expect (fun a ↦ (endpointSign (K i j) : ℝ)*bitWeight (a (i,j))) := by
      congr 1
      funext a
      cases h : a (i,j) <;> norm_num [cubeCode, bitWeight, h]
    _ = _ := by rw [ν.expect_smul, hm, endpointSign_mul]

private theorem cubeCode_secondMoment (K : Matrix m n ℝ) (hK : UnitEntries K) (i : m) (j : n) :
    (cubeProductLaw K hK).expect (fun a ↦ (cubeCode K a i j : ℝ)^2) = |K i j| := by
  let ν := cubeProductLaw K hK
  have hm : ν.expect (fun a ↦ bitWeight (a (i,j))) = |K i j| :=
    productWeight_marginal (fun ij : m × n ↦ |K ij.1 ij.2|) (i,j)
  calc
    _ = ν.expect (fun a ↦ (endpointSign (K i j) : ℝ)^2*bitWeight (a (i,j))) := by
      congr 1
      funext a
      cases h : a (i,j) <;> norm_num [cubeCode, bitWeight, h]
    _ = _ := by rw [ν.expect_smul, hm, endpointSign_sq_mul]

private def cubeRounding (K : Matrix m n ℝ) (hK : UnitEntries K) :
    Rounding (cubeProductLaw K hK) K where
  code := cubeCode K
  adjacent a i j := by
    have h := endpointSign_adjacent (K i j)
    cases ha : a (i,j)
    · simp [cubeCode, ha, Adjacent]
    · simpa [cubeCode, ha] using h
  marginal i j := by rw [cubeCode_expect, clip_eq_of_unit (hK i j)]

/-- Clipping-free independent distortion is exactly the sum of entrywise Bernoulli
variances on every in-range fixed target. -/
theorem independent_noClip_risk_attained (K : Matrix m n ℝ) (hK : UnitEntries K) :
    ∃ (μ : Law Unit) (ν : Law (m × n → Bool)) (U : Rounding μ (1 : Matrix m m ℝ))
      (V : Rounding ν K), UnitEntries (1 : Matrix m m ℝ) ∧
        (1 : Matrix m m ℝ)*K = K ∧ independentMatrixRisk K U V = entrywiseVarianceFloor K := by
  let ν := cubeProductLaw K hK
  let V := cubeRounding K hK
  refine ⟨unitLaw,ν,identityRounding,V,?_,Matrix.one_mul K,?_⟩
  · intro i j
    by_cases hi : i = j <;> simp [Matrix.one_apply, hi]
  · unfold independentMatrixRisk
    rw [Law.expect_product]
    have he (a : Unit) (b : m × n → Bool) :
        identityRounding.code a * V.code b = V.code b := by
      change 1 * V.code b = _
      rw [Matrix.one_mul]
    simp only [he, unitLaw.expect_const, matrixLoss, Matrix.map_apply, Law.expect_sum, entrywiseVarianceFloor]
    apply Finset.sum_congr rfl
    intro i _
    apply Finset.sum_congr rfl
    intro j _
    have hm := cubeCode_expect K hK i j
    have hs := cubeCode_secondMoment K hK i j
    change ν.expect (fun a ↦ (K i j - (cubeCode K a i j : ℝ))^2) = _
    exact (ν.integerCenteredMoment _ _ hm).trans (congrArg (· - (K i j)^2) hs)

end GaugeFloors.Stochastic

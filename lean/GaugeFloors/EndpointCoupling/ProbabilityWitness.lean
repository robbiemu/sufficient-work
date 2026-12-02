module

public import GaugeFloors.EndpointCoupling
public import GaugeFloors.EndpointCoupling.ProbabilityUpper
import Mathlib.Tactic.NormNum

/-! Attainment of the maximum-product event bound by an exact finite coupling. -/

@[expose] public section

namespace GaugeFloors.EndpointCoupling

open Stochastic FixedGridQuantization
open scoped BigOperators

variable {n : Type*} [Fintype n] [Nonempty n] [DecidableEq n]

abbrev EndpointIndex (n : Type*) := Sum (n × n) (n × n)
abbrev EndpointAtoms (n : Type*) := Option (EndpointIndex n → Bool)

private def positiveRounding {Ω : Type*} [Fintype Ω] (μ : Law Ω)
    (Z : Matrix n n ℝ) (hZ : Above Z 0) (choose : Ω → n → n → Bool)
    (hm : ∀ i j, μ.expect (fun a ↦ bitWeight (choose a i j)) = clip (Z i j)) :
    Rounding μ Z where
  code a := Matrix.of fun i j ↦ if choose a i j then 1 else 0
  adjacent a i j := by
    change Adjacent (Z i j) (if choose a i j then 1 else 0)
    cases hc : choose a i j
    · simp [Adjacent]
    · simp [Adjacent, hZ i j]
  marginal i j := by
    have he (a : Ω) : ((if choose a i j then 1 else 0 : ℤ) : ℝ) = bitWeight (choose a i j) := by
      cases choose a i j <;> norm_num [bitWeight]
    simpa only [Matrix.of_apply, he] using hm i j

/-- The optimum floor yields an attaining positive exact factorization and a finite
coupling with the largest possible probability of the saturated ternary product. -/
theorem maximumProbability_attain (K : Matrix n n ℝ) {t : ℝ} (ht : 0 < t)
    (hf : IsGreatest {z | FeasiblePositiveFloor K z} t) :
    ∃ (X Y : Matrix n n ℝ) (μ : Law (EndpointAtoms n)) (U : Rounding μ X) (V : Rounding μ Y),
       X * Y = K ∧ Above X 0 ∧ Above Y 0 ∧ maximumProbability U V = min 1 (√t) := by
  obtain ⟨X, Y, hXY, hX, hY⟩ := balance_positive_floor K hf.1
  have hX0 : Above X 0 := fun i j ↦ (Real.sqrt_pos.mpr ht).trans_le (hX i j)
  have hY0 : Above Y 0 := fun i j ↦ (Real.sqrt_pos.mpr ht).trans_le (hY i j)
  let p : EndpointIndex n → ℝ := Sum.elim (fun ij ↦ clip (X ij.1 ij.2)) (fun ij ↦ clip (Y ij.1 ij.2))
  have hclip {x : ℝ} (hx : 0 < x) : clip x = min 1 x := by
    simp [clip, max_eq_right ((by norm_num : (-1 : ℝ) ≤ 0).trans hx.le)]
  have hp' {x : ℝ} (hx : √t ≤ x) : min 1 (√t) ≤ clip x ∧ clip x ≤ 1 := by
    rw [hclip ((Real.sqrt_pos.mpr ht).trans_le hx)]
    exact ⟨min_le_min_left _ hx, min_le_left _ _⟩
  have hp (i : EndpointIndex n) : min 1 (√t) ≤ p i ∧ p i ≤ 1 := by
    rcases i with ij | ij
    · exact hp' (hX ij.1 ij.2)
    · exact hp' (hY ij.1 ij.2)
  obtain ⟨k, _, μ, hm, hall⟩ := simultaneous_endpoints_attain p
    (fun i ↦ ⟨(le_min zero_le_one (Real.sqrt_nonneg t)).trans (hp i).1, (hp i).2⟩)
  let U := positiveRounding μ X hX0 (fun a i j ↦ selectAllOrResidual a (Sum.inl (i,j)))
    (fun i j ↦ hm (Sum.inl (i,j)))
  let V := positiveRounding μ Y hY0 (fun a i j ↦ selectAllOrResidual a (Sum.inr (i,j)))
    (fun i j ↦ hm (Sum.inr (i,j)))
  refine ⟨X, Y, μ, U, V, hXY, hX0, hY0, le_antisymm (maximumProbability_upper U V (hXY ▸ hf)) ?_⟩
  have hcomp : μ.expect (fun a ↦ allWeight (selectAllOrResidual a)) ≤ maximumProbability U V := by
    apply μ.expect_mono
    intro a
    by_cases ha : ∀ i : EndpointIndex n, selectAllOrResidual a i = true
    · have he : U.code a * V.code a = maximumCode := by
        ext i j
        have hU (k l : n) : U.code a k l = 1 := by
          change (if selectAllOrResidual a (Sum.inl (k,l)) then 1 else 0) = (1 : ℤ)
          simp [ha]
        have hV (k l : n) : V.code a k l = 1 := by
          change (if selectAllOrResidual a (Sum.inr (k,l)) then 1 else 0) = (1 : ℤ)
          simp [ha]
        simp [Matrix.mul_apply, maximumCode, hU, hV]
      simp [allWeight, ha, maximumWeight, he]
    · simp only [allWeight, ha, ite_false, maximumWeight]
      split <;> norm_num
  exact (hp k).1.trans (hall ▸ hcomp)

end GaugeFloors.EndpointCoupling

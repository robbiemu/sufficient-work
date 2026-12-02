module

public import KVReads.Moments.Approximation
public import Mathlib.LinearAlgebra.Lagrange
public import Mathlib.Order.Interval.Finset.Fin

/-! The signed Lagrange weights at alternating extrema of the relative approximation error. -/

@[expose] public section

namespace KVReads.Moments

open scoped BigOperators
open Finset
noncomputable section

/-- One common sign orients the barycentric weights to agree with the alternating residual. -/
def signedNodalWeight {r : ℕ} (x : Fin (r + 2) → ℝ) (σ : ℝ) (i : Fin (r + 2)) : ℝ :=
  (σ * (-1 : ℝ) ^ (r + 1)) * Lagrange.nodalWeight univ x i

theorem signedNodalWeight_eq {r : ℕ} (x : Fin (r + 2) → ℝ) (σ : ℝ) (i : Fin (r + 2)) :
    signedNodalWeight x σ i =
      (σ * (-1 : ℝ) ^ (r + 1)) * (∏ j ∈ univ.erase i, (x i - x j))⁻¹ := by
  simp only [signedNodalWeight, Lagrange.nodalWeight, prod_inv_distrib]

/-- Only the nodes strictly above `i` give negative factors in its Lagrange weight. -/
private theorem abs_nodalWeight {n : ℕ} (x : Fin n → ℝ) (hx : StrictMono x) (i : Fin n) :
    |Lagrange.nodalWeight univ x i| =
      (-1 : ℝ) ^ (Ioi i).card * Lagrange.nodalWeight univ x i := by
  have hfactor (j : Fin n) : |(x i - x j)⁻¹| =
      (if i < j then -1 else 1) * (x i - x j)⁻¹ := by
    by_cases hij : i < j
    · rw [ite_eq_left hij, neg_one_mul, abs_of_neg (inv_lt_zero.mpr (sub_neg.mpr (hx hij)))]
    · have hsub : 0 ≤ x i - x j := sub_nonneg.mpr (hx.monotone (le_of_not_gt hij))
      rw [ite_eq_right hij, one_mul, abs_of_nonneg (inv_nonneg.mpr hsub)]
  have habove : (univ.erase i).filter (fun j ↦ i < j) = Ioi i := by
    ext j
    simp only [mem_filter, mem_erase, mem_univ, and_true, mem_Ioi]
    exact ⟨And.right, fun h ↦ ⟨h.ne', h⟩⟩
  simp only [Lagrange.nodalWeight, abs_prod, hfactor, prod_mul_distrib]
  rw [prod_ite, habove]
  simp

private theorem signedNodalWeight_aligns {r : ℕ} (x : Fin (r + 2) → ℝ) (hx : StrictMono x)
    (σ : ℝ) (hσ : σ = 1 ∨ σ = -1) (i : Fin (r + 2)) :
    signedNodalWeight x σ i * (σ * (-1 : ℝ) ^ (i : ℕ)) = |signedNodalWeight x σ i| := by
  have hexponent : r + 1 = (Ioi i).card + (i : ℕ) := by
    rw [Fin.card_Ioi]
    omega
  have hparity : (-1 : ℝ) ^ (r + 1) = (-1) ^ (Ioi i).card * (-1) ^ (i : ℕ) := by
    rw [← pow_add, ← hexponent]
  have hσsq : σ * σ = 1 := by rcases hσ with rfl | rfl <;> norm_num
  have hσabs : |σ| = 1 := by rcases hσ with rfl | rfl <;> norm_num
  have hisq : (-1 : ℝ) ^ (i : ℕ) * (-1) ^ (i : ℕ) = 1 := by rw [← mul_pow]; simp
  calc
    _ = (σ * σ) * ((-1 : ℝ) ^ (i : ℕ) * (-1) ^ (i : ℕ)) *
          ((-1 : ℝ) ^ (Ioi i).card * Lagrange.nodalWeight univ x i) := by
      rw [signedNodalWeight, hparity]
      ring
    _ = |Lagrange.nodalWeight univ x i| := by rw [hσsq, hisq, one_mul, one_mul, abs_nodalWeight x hx]
    _ = _ := by simp [signedNodalWeight, abs_mul, abs_pow, hσabs]

/-- The degree-`r+1` coefficient of each interpolated monomial of degree at most `r` vanishes. -/
private theorem signedNodalWeight_moment {r : ℕ} (x : Fin (r + 2) → ℝ) (hx : StrictMono x)
    (σ : ℝ) (j : Fin (r + 1)) :
    ∑ i, signedNodalWeight x σ i * (x i) ^ (j : ℕ) = 0 := by
  have hdeg : ((Polynomial.X : Polynomial ℝ) ^ (j : ℕ)).degree <
      ((univ : Finset (Fin (r + 2))).card : WithBot ℕ) := by
    simp only [Polynomial.degree_X_pow, card_univ, Fintype.card_fin]
    exact_mod_cast (show (j : ℕ) < r + 2 by omega)
  have hcoeff := Lagrange.coeff_eq_sum hx.injective.injOn hdeg
  have hsum : ∑ i, (x i) ^ (j : ℕ) / (∏ k ∈ univ.erase i, (x i - x k)) = 0 := by
    simpa [Polynomial.coeff_X_pow, j.isLt.ne'] using hcoeff.symm
  calc
    _ = (σ * (-1 : ℝ) ^ (r + 1)) *
          ∑ i, (x i) ^ (j : ℕ) / (∏ k ∈ univ.erase i, (x i - x k)) := by
      simp only [signedNodalWeight_eq, mul_sum, div_eq_mul_inv]
      exact sum_congr rfl fun i _ ↦ by ring
    _ = 0 := by rw [hsum, mul_zero]

private theorem signedNodalWeight_polyValue {r : ℕ} (x : Fin (r + 2) → ℝ) (hx : StrictMono x)
    (c : Coeff r) (σ : ℝ) : ∑ i, signedNodalWeight x σ i * polyValue c (x i) = 0 := by
  calc
    _ = ∑ j, c j * ∑ i, signedNodalWeight x σ i * (x i) ^ (j : ℕ) := by
      simp only [polyValue, mul_sum]
      rw [sum_comm]
      exact sum_congr rfl fun j _ ↦ sum_congr rfl fun i _ ↦ by ring
    _ = 0 := by simp [signedNodalWeight_moment x hx σ]

/-- At ordered alternating extrema the signed reciprocal products annihilate all reported
moments and attain the relative error in the exponentially weighted sum. -/
theorem signedNodalWeight_spec {r : ℕ} (x : Fin (r + 2) → ℝ) (hx : StrictMono x)
    (c : Coeff r) (δ σ : ℝ) (hσ : σ = 1 ∨ σ = -1)
    (halt : ∀ i, 1 - Real.exp (-(x i)) * polyValue c (x i) =
      (σ * (-1 : ℝ) ^ (i : ℕ)) * δ) :
    (∀ i, signedNodalWeight x σ i ≠ 0) ∧
    (∀ j : Fin (r + 1), ∑ i, signedNodalWeight x σ i * (x i) ^ (j : ℕ) = 0) ∧
    (∀ i, signedNodalWeight x σ i * (σ * (-1 : ℝ) ^ (i : ℕ)) = |signedNodalWeight x σ i|) ∧
    (∑ i, signedNodalWeight x σ i * Real.exp (x i)) =
      δ * ∑ i, |signedNodalWeight x σ i| * Real.exp (x i) := by
  have halign := signedNodalWeight_aligns x hx σ hσ
  refine ⟨?_, signedNodalWeight_moment x hx σ, halign, ?_⟩
  · intro i
    have hσ0 : σ ≠ 0 := by rcases hσ with rfl | rfl <;> norm_num
    exact mul_ne_zero (mul_ne_zero hσ0 (pow_ne_zero _ (by norm_num)))
      (Lagrange.nodalWeight_ne_zero hx.injective.injOn (mem_univ i))
  · have hrow (i : Fin (r + 2)) :
        Real.exp (x i) - polyValue c (x i) = Real.exp (x i) * ((σ * (-1 : ℝ) ^ (i : ℕ)) * δ) := by
      rw [← halt i, mul_sub, mul_one, Real.exp_neg]
      simp
    calc
      _ = ∑ i, signedNodalWeight x σ i * (Real.exp (x i) - polyValue c (x i)) := by
        simp only [mul_sub, sum_sub_distrib, signedNodalWeight_polyValue x hx c σ, sub_zero]
      _ = ∑ i, δ * (|signedNodalWeight x σ i| * Real.exp (x i)) := by
        apply sum_congr rfl
        intro i _
        rw [hrow i, ← halign i]
        ring
      _ = _ := (mul_sum ..).symm

end
end KVReads.Moments

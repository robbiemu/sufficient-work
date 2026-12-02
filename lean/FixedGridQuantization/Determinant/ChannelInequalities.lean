module

public import Mathlib.Analysis.Real.Sqrt
public import Mathlib.Data.Fintype.Basic
import Mathlib.Analysis.MeanInequalities
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! The scalar inequalities that combine the two stochastic determinant bounds. -/

@[expose] public section

open scoped BigOperators

namespace FixedGridQuantization

variable {n : Type*} [Fintype n] [Nonempty n]

/-- The harmonic mean of the square roots is bounded by the root of the arithmetic mean.
Two finite Cauchy–Schwarz inequalities give the needed reciprocal-sum lower bound. -/
theorem sqrt_reciprocal_sum_ge (d : n → ℝ) (hd : ∀ j, 0 < d j) :
    let k : ℝ := Fintype.card n
    let s := (∑ j, d j) / k
    k / √s ≤ ∑ j, (√(d j))⁻¹ := by
  let k : ℝ := Fintype.card n
  let s := (∑ j, d j) / k
  change k / √s ≤ ∑ j, (√(d j))⁻¹
  have hk : 0 < k := by dsimp [k]; exact_mod_cast Fintype.card_pos
  have hdpos : 0 < ∑ j, d j :=
    Finset.sum_pos (fun j _ ↦ hd j) Finset.univ_nonempty
  have hs : 0 < s := div_pos hdpos hk
  have hsqrt : 0 < √s := Real.sqrt_pos.mpr hs
  have hsum : ∑ j, d j = k * s := by
    dsimp [s]
    field_simp [hk.ne']
  let A := ∑ j, √(d j)
  let B := ∑ j, (√(d j))⁻¹
  have hA : 0 ≤ A := Finset.sum_nonneg fun _ _ ↦ Real.sqrt_nonneg _
  have hB : 0 ≤ B := Finset.sum_nonneg fun _ _ ↦ by positivity
  have hCS₁ : A ≤ k * √s := by
    have h := Real.sum_mul_le_sqrt_mul_sqrt Finset.univ (fun _ : n ↦ 1) (fun j ↦ √(d j))
    simp only [one_mul, one_pow, Finset.sum_const, Finset.card_univ, nsmul_eq_mul,
      mul_one, fun j ↦ Real.sq_sqrt (hd j).le] at h
    change A ≤ √k * √(∑ j, d j) at h
    rwa [hsum, Real.sqrt_mul hk.le, ← mul_assoc, Real.mul_self_sqrt hk.le] at h
  have hCS₂ : k ≤ √A * √B := by
    have h := Real.sum_sqrt_mul_sqrt_le Finset.univ
      (f := fun j ↦ √(d j)) (g := fun j ↦ (√(d j))⁻¹)
      (fun _ ↦ Real.sqrt_nonneg _) (fun _ ↦ by positivity)
    have hone (j : n) : √(√(d j)) * √((√(d j))⁻¹) = 1 := by
      rw [← Real.sqrt_mul (Real.sqrt_nonneg _), mul_inv_cancel₀ (Real.sqrt_pos.mpr (hd j)).ne',
        Real.sqrt_one]
    simpa only [hone, Finset.sum_const, Finset.card_univ, nsmul_eq_mul, mul_one] using h
  have hkAB : k ^ 2 ≤ A * B := by
    have hsq := pow_le_pow_left₀ hk.le hCS₂ 2
    rwa [mul_pow, Real.sq_sqrt hA, Real.sq_sqrt hB] at hsq
  have hM := hkAB.trans (mul_le_mul_of_nonneg_right hCS₁ hB)
  apply (div_le_iff₀ hsqrt).mpr
  apply le_of_mul_le_mul_left _ hk
  simpa only [pow_two, mul_assoc, mul_comm (√s) B] using hM

theorem sqrt_channel_floor_le (d u v : n → ℝ) (hd : ∀ j, 0 < d j)
    (hu : ∀ j, 0 ≤ u j) (hv : ∀ j, 0 ≤ v j) {t : ℝ} (_ht : 0 ≤ t)
    (hfloor : ∀ j, t ≤ d j * u j * v j) :
    let k : ℝ := Fintype.card n
    let s := (∑ j, d j) / k
    k * √t / √s ≤ √(∑ j, u j) * √(∑ j, v j) := by
  let k : ℝ := Fintype.card n
  let s := (∑ j, d j) / k
  change k * √t / √s ≤ √(∑ j, u j) * √(∑ j, v j)
  have hpoint (j : n) : √t * (√(d j))⁻¹ ≤ √(u j) * √(v j) := by
    have h := Real.sqrt_le_sqrt (hfloor j)
    rw [Real.sqrt_mul (mul_nonneg (hd j).le (hu j)), Real.sqrt_mul (hd j).le] at h
    rw [← div_eq_mul_inv]
    exact (div_le_iff₀ (Real.sqrt_pos.mpr (hd j))).mpr (by
      simpa only [mul_assoc, mul_comm (√(d j))] using h)
  calc
    _ = √t * (k / √s) := by ring
    _ ≤ √t * ∑ j, (√(d j))⁻¹ :=
      mul_le_mul_of_nonneg_left (sqrt_reciprocal_sum_ge d hd) (Real.sqrt_nonneg _)
    _ = ∑ j, √t * (√(d j))⁻¹ := Finset.mul_sum ..
    _ ≤ ∑ j, √(u j) * √(v j) := Finset.sum_le_sum fun j _ ↦ hpoint j
    _ ≤ _ := Real.sum_sqrt_mul_sqrt_le _ hu hv

theorem product_le_mean_pow_card (d : n → ℝ) (hd : ∀ j, 0 ≤ d j) :
    (∏ j, d j) ≤ ((∑ j, d j) / Fintype.card n) ^ Fintype.card n := by
  let k : ℝ := Fintype.card n
  have hk : 0 < k := by dsimp [k]; exact_mod_cast Fintype.card_pos
  have h := Real.geom_mean_le_arith_mean Finset.univ (fun _ : n ↦ 1) d
    (fun _ _ ↦ zero_le_one) (by simpa [k] using hk) (fun j _ ↦ hd j)
  simp only [Real.rpow_one, Finset.sum_const, Finset.card_univ, nsmul_eq_mul, mul_one, one_mul] at h
  change (∏ j, d j) ^ k⁻¹ ≤ (∑ j, d j) / k at h
  have hp := pow_le_pow_left₀ (Real.rpow_nonneg (Finset.prod_nonneg fun j _ ↦ hd j) _) h (Fintype.card n)
  have heq : ((∏ j, d j) ^ k⁻¹) ^ Fintype.card n = ∏ j, d j := by
    rw [← Real.rpow_natCast]
    change ((∏ j, d j) ^ k⁻¹) ^ k = _
    rw [← Real.rpow_mul (Finset.prod_nonneg fun j _ ↦ hd j), inv_mul_cancel₀ hk.ne', Real.rpow_one]
  exact heq ▸ hp

end FixedGridQuantization

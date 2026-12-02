module

public import GradientSelection.Pairwise.Angles
import Mathlib.Analysis.Convex.Jensen
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Exact maximization of the pairwise correction over a closed feasible angle-cosine interval. -/

@[expose] public section

open Set

namespace GradientSelection.Pairwise

noncomputable def angularKappa (r e : ℝ) : ℝ :=
  r * e - √((1 - r ^ 2) * (1 - e ^ 2))

def unitCosines : Set ℝ := Icc (-1) 1

private theorem radicand_nonneg {x : ℝ} (hx : x ∈ unitCosines) : 0 ≤ 1 - x ^ 2 := by
  apply sub_nonneg.mpr
  simpa only [one_pow] using sq_le_sq' hx.1 hx.2

private theorem semicircle_jensen {x y a b : ℝ} (hx : x ∈ unitCosines) (hy : y ∈ unitCosines)
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hab : a + b = 1) :
    a * √(1 - x ^ 2) + b * √(1 - y ^ 2) ≤ √(1 - (a * x + b * y) ^ 2) := by
  let X := √(1 - x ^ 2)
  let Y := √(1 - y ^ 2)
  have hX : X ^ 2 = 1 - x ^ 2 := Real.sq_sqrt (radicand_nonneg hx)
  have hY : Y ^ 2 = 1 - y ^ 2 := Real.sq_sqrt (radicand_nonneg hy)
  have hdot : x * y + X * Y ≤ 1 :=
    by nlinarith [sq_nonneg (x - y), sq_nonneg (X - Y)]
  have hnorm : (a * x + b * y) ^ 2 + (a * X + b * Y) ^ 2 ≤ 1 := calc
    _ = a ^ 2 * (x ^ 2 + X ^ 2) + b ^ 2 * (y ^ 2 + Y ^ 2) + 2 * a * b * (x*y + X*Y) := by ring
    _ = a ^ 2 + b ^ 2 + 2 * a * b * (x*y + X*Y) := by rw [hX, hY]; ring
    _ ≤ a ^ 2 + b ^ 2 + 2 * a * b * 1 :=
      add_le_add le_rfl (mul_le_mul_of_nonneg_left hdot (by positivity))
    _ = 1 := by nlinarith [congrArg (fun s : ℝ ↦ s ^ 2) hab]
  have hr : 0 ≤ 1 - (a * x + b * y) ^ 2 :=
    by linarith [sq_nonneg (a * X + b * Y)]
  change a * X + b * Y ≤ √(1 - (a * x + b * y) ^ 2)
  apply (sq_le_sq₀ (by dsimp [X, Y]; positivity) (Real.sqrt_nonneg _)).mp
  rw [Real.sq_sqrt hr]
  linarith

theorem angularKappa_convex (e : ℝ) : ConvexOn ℝ unitCosines (fun r ↦ angularKappa r e) := by
  have hconv : Convex ℝ unitCosines := convex_Icc ..
  refine ⟨hconv, ?_⟩
  intro x hx y hy a b ha hb hab
  have hz : a * x + b * y ∈ unitCosines := hconv hx hy ha hb hab
  dsimp [angularKappa]
  rw [Real.sqrt_mul (radicand_nonneg hz), Real.sqrt_mul (radicand_nonneg hx),
    Real.sqrt_mul (radicand_nonneg hy)]
  have h := mul_le_mul_of_nonneg_right (semicircle_jensen hx hy ha hb hab)
    (Real.sqrt_nonneg (1 - e ^ 2))
  nlinarith

theorem angularKappa_minimum {r e : ℝ} (hr : r ∈ unitCosines) (he : e ∈ unitCosines) :
    angularKappa (-e) e ≤ angularKappa r e := by
  let R := √(1 - r ^ 2)
  let E := √(1 - e ^ 2)
  have hR : R ^ 2 = 1 - r ^ 2 := Real.sq_sqrt (radicand_nonneg hr)
  have hE : E ^ 2 = 1 - e ^ 2 := Real.sq_sqrt (radicand_nonneg he)
  unfold angularKappa
  rw [neg_sq, Real.sqrt_mul (radicand_nonneg he), Real.sqrt_mul (radicand_nonneg hr)]
  change -e * e - E * E ≤ r * e - R * E
  nlinarith [sq_nonneg (r + e), sq_nonneg (R - E)]

def worstLatentCosine (lo hi e : ℝ) : ℝ := max lo (min hi (-e))

theorem angularSupport_max_on_interval {lo hi e f g : ℝ}
    (hlo : lo ∈ unitCosines) (hhi : hi ∈ unitCosines) (hle : lo ≤ hi)
    (he : e ∈ unitCosines) (hf : 0 ≤ f) (hg : 0 ≤ g) :
    let r := worstLatentCosine lo hi e
    r ∈ Icc lo hi ∧
      ∀ t ∈ Icc lo hi, angularSupport f g t e ≤ angularSupport f g r e := by
  let r := worstLatentCosine lo hi e
  have hneg : -e ∈ unitCosines := ⟨by linarith [he.2], by linarith [he.1]⟩
  have hr : r ∈ Icc lo hi := ⟨le_max_left _ _, max_le hle (min_le_left _ _)⟩
  refine ⟨hr, ?_⟩
  intro t ht
  have ht' : t ∈ unitCosines := ⟨hlo.1.trans ht.1, ht.2.trans hhi.2⟩
  have hglobal := angularKappa_minimum ht' he
  have hκ : angularKappa r e ≤ angularKappa t e := by
    by_cases hx : -e ≤ lo
    · have hr_eq : r = lo := max_eq_left ((min_le_right _ _).trans hx)
      rw [hr_eq]
      exact ((angularKappa_convex e).le_max_of_mem_Icc hneg ht' ⟨hx, ht.1⟩).trans_eq
        (max_eq_right hglobal)
    by_cases hy : hi ≤ -e
    · have hr_eq : r = hi := by simp [r, worstLatentCosine, min_eq_left hy, max_eq_right hle]
      rw [hr_eq]
      exact ((angularKappa_convex e).le_max_of_mem_Icc ht' hneg ⟨ht.2, hy⟩).trans_eq
        (max_eq_left hglobal)
    · have hr_eq : r = -e := by
        simp [r, worstLatentCosine, min_eq_right (le_of_not_ge hy), max_eq_right (le_of_not_ge hx)]
      rwa [hr_eq]
  unfold angularSupport
  apply Real.sqrt_le_sqrt
  change f ^ 2 + g ^ 2 - 2 * f * g * angularKappa t e ≤ f ^ 2 + g ^ 2 - 2 * f * g * angularKappa r e
  have h := mul_le_mul_of_nonneg_left hκ (show 0 ≤ 2 * f * g by positivity)
  linarith

end GradientSelection.Pairwise

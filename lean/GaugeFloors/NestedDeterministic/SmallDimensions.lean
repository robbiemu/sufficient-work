module

public import GaugeFloors.NestedDeterministic.Deficit
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum.RealSqrt

/-! The remaining two entry cubes. In dimension two the determinant improves the
second-singular-value estimate. In dimension three the total deficit alone suffices. -/

@[expose] public section

namespace GaugeFloors.NestedDeterministic

open Real Matrix
open scoped BigOperators

private theorem two_det {K : Matrix (Fin 2) (Fin 2) ℝ} (c : SignedCube K) :
    matrixSingularValue K 0 * matrixSingularValue K 1 ≤ 2*c.total := by
  have hm : |K.det| = matrixSingularValue K 0 * matrixSingularValue K 1 := by
    simpa using abs_det_eq_leading_mul_tail K
  rw [← hm, ← c.det_eq, Matrix.det_fin_two]
  let a := c.deficit (0,0)
  let b := c.deficit (0,1)
  let e := c.deficit (1,0)
  let f := c.deficit (1,1)
  have he (i j : Fin 2) : c.S i j = 2 - c.deficit (i,j) := by simp [SignedCube.deficit]
  simp only [he]
  have ht : c.total = a+b+e+f := by simp [SignedCube.total, Fintype.sum_prod_type, Fin.sum_univ_two, a,b,e,f]; ring
  rw [ht]
  change |(2-a)*(2-f) - (2-b)*(2-e)| ≤ _
  have h₁ : a*f ≤ 2*a := by
    simpa [mul_comm] using mul_le_mul_of_nonneg_right (c.deficit_le (1,1)) (c.deficit_nonneg (0,0))
  have h₂ : b*e ≤ 2*b := by
    simpa [mul_comm] using mul_le_mul_of_nonneg_right (c.deficit_le (1,0)) (c.deficit_nonneg (0,1))
  have h₃ : 0 ≤ a*f := mul_nonneg (c.deficit_nonneg _) (c.deficit_nonneg _)
  have h₄ : 0 ≤ b*e := mul_nonneg (c.deficit_nonneg _) (c.deficit_nonneg _)
  have ha : 0 ≤ a := c.deficit_nonneg _
  have hb : 0 ≤ b := c.deficit_nonneg _
  have he' : 0 ≤ e := c.deficit_nonneg _
  have hf : 0 ≤ f := c.deficit_nonneg _
  exact abs_le.mpr ⟨by linarith only [h₁,h₂,h₃,h₄,ha,hb,he',hf], by linarith only [h₁,h₂,h₃,h₄,ha,hb,he',hf]⟩

theorem cube_gap_two (K : Matrix (Fin 2) (Fin 2) ℝ) (h : ∀ i j, |K i j| ≤ 2)
    (hn : NearestMaximum K) : 1 < √(matrixSingularValue K 0) - √(matrixSingularValue K 1) := by
  obtain ⟨c⟩ := signed_cube (n := 1) K (by norm_num; exact h) hn
  obtain ⟨hb, he, _⟩ := deficit_bounds (n := 1) c hn
  norm_num at hb he
  have hdet := two_det c
  have hr : (79/25 : ℝ) < loweredRadius 1 := by
    unfold loweredRadius
    rw [Real.lt_sqrt (by norm_num)]
    norm_num
  have hmid := nearest_midpoint (n := 1) K hn
  norm_num at hmid
  have hm : 179/50 < matrixSingularValue K 0 := by linarith
  have hsmall : c.total < 111/100 := by
    by_contra! hh
    have hs := (sq_le_sq₀ (by linarith : 0 ≤ 2-c.total) (by norm_num : (0:ℝ) ≤ 89/100)).mpr
      (by linarith : 2-c.total ≤ 89/100)
    have hm2 := (sq_lt_sq₀ (by norm_num) (matrixSingularValue_nonneg K 0)).mpr hm
    linarith only [hs, he, hm2]
  have hd : matrixSingularValue K 1 < 16/25 := by
    by_contra! hh
    nlinarith only [mul_le_mul_of_nonneg_left hh (matrixSingularValue_nonneg K 0), hm, hdet, hsmall]
  have hlo : (9/5 : ℝ) < √(matrixSingularValue K 0) := (Real.lt_sqrt (by norm_num)).mpr (by linarith)
  have hhi : √(matrixSingularValue K 1) < (4/5 : ℝ) := (Real.sqrt_lt' (by norm_num)).mpr (by linarith)
  linarith

theorem cube_gap_three (K : Matrix (Fin 3) (Fin 3) ℝ) (h : ∀ i j, |K i j| ≤ 3)
    (hn : NearestMaximum K) : 3/2 < √(matrixSingularValue K 0) - √(matrixSingularValue K 1) := by
  obtain ⟨c⟩ := signed_cube (n := 2) K (by norm_num; exact h) hn
  obtain ⟨hb, he, hd⟩ := deficit_bounds (n := 2) c hn
  norm_num at hb he
  have hmid := nearest_midpoint (n := 2) K hn
  norm_num at hmid
  have hr : (81/10 : ℝ) < loweredRadius 2 := by
    unfold loweredRadius
    rw [Real.lt_sqrt (by norm_num)]
    norm_num
  have hm : 171/20 < matrixSingularValue K 0 := by linarith
  have hsmall : c.total < 39/20 := by
    by_contra! hh
    have hs := (sq_le_sq₀ (by linarith : 0 ≤ 3-c.total) (by norm_num : (0:ℝ) ≤ 21/20)).mpr
      (by linarith : 3-c.total ≤ 21/20)
    have hm2 := (sq_lt_sq₀ (by norm_num) (matrixSingularValue_nonneg K 0)).mpr hm
    linarith only [hs, he, hm2]
  have hlo : (29/10 : ℝ) < √(matrixSingularValue K 0) := (Real.lt_sqrt (by norm_num)).mpr (by linarith)
  have hhi : √(matrixSingularValue K 1) < (7/5 : ℝ) := (Real.sqrt_lt' (by norm_num)).mpr (by linarith)
  linarith

end GaugeFloors.NestedDeterministic

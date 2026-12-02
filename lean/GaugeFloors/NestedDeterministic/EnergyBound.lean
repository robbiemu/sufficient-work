module

public import GaugeFloors.NestedDeterministic.Competitor
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.NormNum.RealSqrt

/-! The squared Frobenius budget of the supplied entry cube and the rank-one competitor
already force the required gap in dimension at least four. -/

@[expose] public section

namespace GaugeFloors.NestedDeterministic

open Real Matrix
open scoped BigOperators

variable {n : ℕ}

theorem nearest_major_lower [NeZero n] (K : Matrix (Fin (n+1)) (Fin (n+1)) ℝ) (h : NearestMaximum K) :
    (n+1 : ℝ)^2 - 1/2 < matrixSingularValue K 0 := by
  have hdim : 1 ≤ (n : ℝ) := by exact_mod_cast Nat.one_le_iff_ne_zero.mpr (NeZero.ne n)
  have hr : (n+1 : ℝ)^2 - 1 < loweredRadius n := by
    unfold loweredRadius
    apply (Real.lt_sqrt (by nlinarith : 0 ≤ (n+1 : ℝ)^2-1)).mpr
    nlinarith
  linarith only [nearest_midpoint K h, hr]

theorem two_term_energy [NeZero n] (K : Matrix (Fin (n+1)) (Fin (n+1)) ℝ) :
    matrixSingularValue K 0 ^ 2 + matrixSingularValue K 1 ^ 2 ≤ frobeniusSquare K := by
  rw [frobenius_singular, Fin.sum_univ_succ]
  apply add_le_add_right
  exact Finset.single_le_sum (f := fun j : Fin n ↦ matrixSingularValue K j.succ ^2)
    (fun i _ ↦ sq_nonneg _) (Finset.mem_univ (0 : Fin n))

theorem cube_energy (K : Matrix (Fin (n+1)) (Fin (n+1)) ℝ) (h : ∀ i j, |K i j| ≤ n+1) :
    frobeniusSquare K ≤ (n+1 : ℝ)^4 := by
  have hsq (i j : Fin (n+1)) : K i j ^ 2 ≤ (n+1 : ℝ)^2 :=
    sq_le_sq.mpr (by simpa only [abs_of_nonneg (show 0 ≤ (n+1 : ℝ) by positivity)] using h i j)
  calc
    frobeniusSquare K ≤ ∑ _ : Fin (n+1), ∑ _ : Fin (n+1), (n+1 : ℝ)^2 :=
      Finset.sum_le_sum fun i _ ↦ Finset.sum_le_sum fun j _ ↦ hsq i j
    _ = _ := by simp; ring

/-- In dimensions four and above the competitor midpoint plus the cube energy budget suffice. -/
theorem cube_gap_large [NeZero n] (K : Matrix (Fin (n+1)) (Fin (n+1)) ℝ) (hn : 3 ≤ n)
    (h : ∀ i j, |K i j| ≤ n+1) (hnear : NearestMaximum K) :
    (n+1 : ℝ)/2 < √(matrixSingularValue K 0) - √(matrixSingularValue K 1) := by
  let m := matrixSingularValue K 0
  let d := matrixSingularValue K 1
  have he : m^2 + d^2 ≤ (n+1 : ℝ)^4 := (two_term_energy K).trans (cube_energy K h)
  have hm : (n+1 : ℝ)^2 - 1/2 < m := nearest_major_lower K hnear
  change _ < √m - √d
  rcases eq_or_lt_of_le hn with hn | hn
  · subst n
    have hmid := nearest_midpoint K hnear
    have hr : (150996/10000 : ℝ) < loweredRadius 3 := by
      unfold loweredRadius
      rw [Real.lt_sqrt (by norm_num)]
      norm_num
    have hm' : (155498/10000 : ℝ) < m := by dsimp [m]; norm_num at hmid; linarith
    have hlo : (3943/1000 : ℝ) < √m := (Real.lt_sqrt (by norm_num)).mpr (by linarith)
    have hd' : d < 3769/1000 := by
      by_contra! hh
      norm_num at he
      nlinarith only [he, (sq_lt_sq₀ (by norm_num) (le_trans (by norm_num) hm'.le)).mpr hm',
        (sq_le_sq₀ (by norm_num) (matrixSingularValue_nonneg K 1)).mpr hh]
    have hhi : √d < (1942/1000 : ℝ) := (Real.sqrt_lt' (by norm_num)).mpr (by linarith)
    norm_num
    linarith
  · have hdim : 5 ≤ (n+1 : ℝ) := by exact_mod_cast (show 5 ≤ n+1 by omega)
    have hp : 0 ≤ (n+1 : ℝ)^2 - 1/2 := by nlinarith
    have hm2 := (sq_lt_sq₀ hp (matrixSingularValue_nonneg K 0)).mpr hm
    have hdb : d < (n+1 : ℝ) := by
      by_contra! hh
      nlinarith only [he, hm2, (sq_le_sq₀ (by positivity) (matrixSingularValue_nonneg K 1)).mpr hh]
    have hlo : 19/20*(n+1 : ℝ) < √m := by
      apply (Real.lt_sqrt (by positivity)).mpr
      nlinarith only [hm, (sq_le_sq₀ (by norm_num) (by positivity)).mpr hdim]
    have hhi : √d < 9/20*(n+1 : ℝ) := by
      apply (Real.sqrt_lt' (by positivity)).mpr
      nlinarith only [hdb, mul_nonneg (sub_nonneg.mpr hdim) (show 0 ≤ (n+1 : ℝ) by positivity), hdim]
    linarith

end GaugeFloors.NestedDeterministic

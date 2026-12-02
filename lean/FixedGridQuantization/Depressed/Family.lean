module

public import FixedGridQuantization.Depressed.Threshold
public import FixedGridQuantization.InRangeFamily
import Mathlib.Data.Fintype.Lattice
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

@[expose] public section

open scoped BigOperators Matrix

namespace FixedGridQuantization.Depressed

variable {n : Type*} [Fintype n] [DecidableEq n] [Nonempty n]

/-- An algebraic exclusion at the open ternary endpoint, valid also when
q−δ−n/4 is negative. -/
theorem unreachable_of_squared_bound {q δ : ℝ} (hsize : 2 ≤ Fintype.card n)
    (hδ : 0 < δ) (hδq : δ < q)
    (hcomp : (q-δ-(Fintype.card n : ℝ)/4)^2 ≤ ((Fintype.card n : ℝ)-1)*δ) :
    ¬ Attainable (twoLevel (n := n) (-δ) q) (allMaximum n) := by
  let k : ℝ := Fintype.card n
  have hk : 2 ≤ k := by dsimp [k]; exact_mod_cast hsize
  intro h
  have hf := (channelAbove_iff_floor hsize hδ hδq).mp ((allMaximum_iff_channelFloor _).mp h)
  have hm := (floor_gt_iff_mixed hk hδ hδq (by norm_num : 0 ≤ (1/4 : ℝ))).mp hf
  rw [show √(1/4 : ℝ) = 1/2 by apply (Real.sqrt_eq_iff_eq_sq (by norm_num) (by norm_num)).mpr; norm_num] at hm
  have hr : √((k-1)*δ) < q-δ-k/4 := by linarith
  have hs := (sq_lt_sq₀ (Real.sqrt_nonneg _) ((Real.sqrt_nonneg _).trans hr.le)).mpr hr
  rw [Real.sq_sqrt (mul_nonneg (by linarith) hδ.le)] at hs
  exact hs.not_ge hcomp

omit [DecidableEq n] in
/-- Decreasing the scale of a target preserves failure of all-maximum reachability. -/
private theorem scale_unreachable (K : Matrix n n ℝ) {a : ℝ} (ha : 0 < a) (ha' : a ≤ 1)
    (hK : ¬ Attainable K (allMaximum n)) :
    ¬ Attainable (a • K) (allMaximum n) := by
  intro h
  obtain ⟨X,Y,hXY,hX,hY⟩ := (allMaximum_iff_positiveFactors _).mp h
  apply hK
  apply (allMaximum_iff_positiveFactors _).mpr
  refine ⟨a⁻¹ • X,Y,?_,?_,hY⟩
  · rw [Matrix.smul_mul, hXY, smul_smul, inv_mul_cancel₀ ha.ne', one_smul]
  · intro i j
    change 1/2 < a⁻¹ * X i j
    rw [← div_eq_inv_mul]
    apply (lt_div_iff₀ ha).mpr
    linarith [hX i j]

theorem inRangeFamily_unreachable (hsize : 2 ≤ Fintype.card n) :
    ¬ Attainable (inRangeFamily (n := n)) (allMaximum n) := by
  let k : ℝ := Fintype.card n
  have hk : 2 ≤ k := by dsimp [k]; exact_mod_cast hsize
  have hd : 0 < 7*k/20 := by linarith
  have hdq : 7*k/20 < k := by linarith
  have hb : (k-7*k/20-k/4)^2 ≤ (k-1)*(7*k/20) := by
    nlinarith [mul_nonneg (show 0 ≤ k by linarith) (show 0 ≤ 19*k-35 by linarith)]
  change ¬ Attainable ((1-1/(100*k)) • twoLevel (-(7*k/20)) k) (allMaximum n)
  apply scale_unreachable
  · apply sub_pos.mpr ((div_lt_one (by linarith)).mpr (by linarith))
  · exact sub_le_self _ (one_div_nonneg.mpr (by linarith))
  · exact unreachable_of_squared_bound hsize hd hdq hb

/-- Corollary on the explicit family: every actually reachable ternary symbol
costs at least 7n/150 above the alphabet minimum. -/
theorem inRangeFamily_gap (hsize : 2 ≤ Fintype.card n) (Z : Matrix n n ℝ)
    (hZ : Attainable inRangeFamily Z) :
    matrixLoss (inRangeFamily (n := n)) (allMaximum n) + (7/150 : ℝ)*Fintype.card n ≤
      matrixLoss inRangeFamily Z :=
  inRangeFamily_attainable_margin (inRangeFamily_unreachable hsize) Z hZ

end FixedGridQuantization.Depressed

module

public import FixedGridQuantization.Coupled.AdjacentNormalization
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-! The continuous obstruction in the canonical adjacent cells. -/

@[expose] public section

namespace FixedGridQuantization.Coupled

noncomputable def adjacentTarget (e : ℝ) : Mat₂ := !![3/2+e, 3/2-e; 3/2-e, 1/2+e]

private theorem no_positive_left_det {e : ℝ} (he : 0 < e) (he' : e ≤ 1/20)
    (X Y : Mat₂) (hK : X*Y = adjacentTarget e)
    (hX : roundMatrix X = adjacentFactor) (hY : roundMatrix Y = adjacentFactor)
    (hdet : 0 < X.det) : False := by
  let x := X 0 0
  let y := X 0 1
  let z := X 1 0
  let w := X 1 1
  let u := Y 0 0
  let v := Y 0 1
  let r := Y 1 0
  let s := Y 1 1
  have E (i l : Fin 2) : X i 0 * Y 0 l + X i 1 * Y 1 l = adjacentTarget e i l := by
    simpa only [Matrix.mul_apply, Fin.sum_univ_two] using congrArg (fun M : Mat₂ ↦ M i l) hK
  have ha : x*u+y*r = 3/2+e := E 0 0
  have hb : x*v+y*s = 3/2-e := E 0 1
  have hc : z*u+w*r = 3/2-e := E 1 0
  have hd : z*v+w*s = 1/2+e := E 1 1
  have hx := (ternary_eq_one_iff x).1 (congrArg (fun M : Mat₂ ↦ M 0 0) hX)
  have hy := (ternary_eq_one_iff y).1 (congrArg (fun M : Mat₂ ↦ M 0 1) hX)
  have hz := (ternary_eq_one_iff z).1 (congrArg (fun M : Mat₂ ↦ M 1 0) hX)
  have hw := (ternary_eq_zero_iff w).1 (congrArg (fun M : Mat₂ ↦ M 1 1) hX)
  have hu := (ternary_eq_one_iff u).1 (congrArg (fun M : Mat₂ ↦ M 0 0) hY)
  have hv := (ternary_eq_one_iff v).1 (congrArg (fun M : Mat₂ ↦ M 0 1) hY)
  have hr := (ternary_eq_one_iff r).1 (congrArg (fun M : Mat₂ ↦ M 1 0) hY)
  have hs := (ternary_eq_zero_iff s).1 (congrArg (fun M : Mat₂ ↦ M 1 1) hY)
  rw [Matrix.det_fin_two] at hdet
  change 0 < x*w-y*z at hdet
  have hx_pos : 0 < x := by linarith only [hx]
  have hy_pos : 0 < y := by linarith only [hy]
  have hz_pos : 0 < z := by linarith only [hz]
  have hv_pos : 0 < v := by linarith only [hv]
  have hw_pos : 0 < w := by
    by_contra! hn
    linarith only [hdet, mul_pos hy_pos hz_pos, mul_nonpos_of_nonneg_of_nonpos hx_pos.le hn]
  have hyw : w < y := hw.2.trans_lt hy
  have hxz : z < x := by
    by_contra! hn
    nlinarith only [hdet, mul_le_mul hn hyw.le hw_pos.le hz_pos.le]
  have small : (x-z)+(y-w) < 4*e := by
    nlinarith only [ha, hc, mul_pos (sub_pos.mpr hxz) (sub_pos.mpr hu),
      mul_pos (sub_pos.mpr hyw) (sub_pos.mpr hr)]
  have small_y : y < 1/2+4*e := by linarith only [small, hxz, hw.2]
  have small_v : v < 2*(3/2-e) + 1/2+4*e := by
    nlinarith only [small_y, hb, mul_pos (sub_pos.mpr hx) hv_pos,
      mul_nonneg hy_pos.le (by linarith only [hs.1] : 0 ≤ s + 1/2)]
  have gap : (3/2-e)-(1/2+e) < ((x-z)+(y-w))*v := by
    nlinarith only [hb, hd, mul_pos (sub_pos.mpr hyw) (sub_pos.mpr (hs.2.trans_lt hv))]
  have upper₁ := mul_lt_mul_of_pos_right small hv_pos
  have upper₂ := mul_lt_mul_of_pos_left small_v (by linarith only [he] : 0 < 4*e)
  have cap := mul_nonneg (sub_nonneg.mpr he') (by linarith only [he] : 0 ≤ 1/20+e)
  nlinarith only [gap, upper₁, upper₂, cap, he']

private theorem transpose_canonical {M : Mat₂} (h : roundMatrix M = adjacentFactor) :
    roundMatrix M.transpose = adjacentFactor := by
  change (roundMatrix M).transpose = adjacentFactor
  rw [h]
  ext i j
  fin_cases i <;> fin_cases j <;> rfl

/-- The nearest product is unreachable by any real factorization in the stated interval. -/
theorem adjacent_unattainable {e : ℝ} (he : 0 < e) (he' : e ≤ 1/20) :
    ¬ Attainable (adjacentTarget e) adjacentCode := by
  intro h
  obtain ⟨X,Y,hK,hX,hY⟩ := adjacent_canonical_factors h
  by_cases hx : 0 < X.det
  · exact no_positive_left_det he he' X Y hK hX hY hx
  have hprod : X.det * Y.det = 5*e-3/2 := by
    rw [← Matrix.det_mul, hK, adjacentTarget, Matrix.det_fin_two]
    simp
    ring
  have hy : 0 < Y.det := by
    by_contra! hn
    linarith only [mul_nonneg_of_nonpos_of_nonpos (le_of_not_gt hx) hn, hprod, he']
  have ht : Y.transpose * X.transpose = adjacentTarget e := by
    rw [← Matrix.transpose_mul, hK]
    ext i j
    fin_cases i <;> fin_cases j <;> rfl
  exact no_positive_left_det he he' _ _ ht (transpose_canonical hY) (transpose_canonical hX)
    (by simpa only [Matrix.det_transpose] using hy)

end FixedGridQuantization.Coupled

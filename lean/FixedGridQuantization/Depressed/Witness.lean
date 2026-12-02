module

public import FixedGridQuantization.Determinant.Symmetric
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

@[expose] public section

open scoped BigOperators Matrix

namespace FixedGridQuantization.Depressed

variable {n : Type*} [Fintype n] [DecidableEq n] [Nonempty n]

omit [Nonempty n] in
private theorem twoLevel_mul (a b c d : ℝ) :
    twoLevel (n := n) a b * twoLevel c d =
      twoLevel (a*c) (a*d + b*c + (Fintype.card n : ℝ)*b*d) := by
  let J : Matrix n n ℝ := Matrix.of fun _ _ ↦ 1
  have hJ : J * J = (Fintype.card n : ℝ) • J := by
    ext i j
    simp [J, Matrix.mul_apply]
  change (a • 1 + b • J) * (c • 1 + d • J) = (a*c) • 1 + _ • J
  simp only [Matrix.add_mul, Matrix.mul_add, Matrix.smul_mul, Matrix.mul_smul,
    Matrix.one_mul, Matrix.mul_one, hJ, smul_add, smul_smul]
  ext i j
  simp only [Matrix.add_apply, Matrix.smul_apply, smul_eq_mul]
  ring

omit [Nonempty n] in
/-- The inverse of the row-stochastic matrix xI+vJ is (I−vJ)/x. -/
theorem witness_inverse {x v : ℝ} (hx : 0 < x) (hrow : x+(Fintype.card n : ℝ)*v=1) :
    (twoLevel (n := n) x v)⁻¹ = twoLevel (1/x) (-v/x) := by
  apply Matrix.inv_eq_right_inv
  rw [twoLevel_mul]
  have hc : x*(-v/x)+v*(1/x)+(Fintype.card n : ℝ)*v*(-v/x)=0 := by
    field_simp [hx.ne']
    linear_combination -v*hrow
  rw [hc, mul_one_div_cancel hx.ne']
  simp [twoLevel]

omit [Nonempty n] in
/-- At x=√d/√m take A=xI+vJ and C=qJ−δA⁻¹. Here C has diagonal floor w
and off-diagonal excess e=δ/x. Thus A and C=mB are actual factors of K. -/
theorem witness {q δ : ℝ} (hsize : 2 ≤ Fintype.card n) (hδ : 0 < δ) (hδq : δ < q) :
    let k : ℝ := Fintype.card n
    let floor := ((√(k*q-δ)-√((k-1)*δ))/k)^2
    ∃ X Y : Matrix n n ℝ, X*Y = twoLevel (-δ) q ∧ Above X 0 ∧ Above Y 0 ∧
      ∀ i j l, floor ≤ X i j * Y j l := by
  let k : ℝ := Fintype.card n
  let a := √(k*q-δ)
  let b := √((k-1)*δ)
  have hk2 : 2 ≤ k := by dsimp [k]; exact_mod_cast hsize
  have hk : 0 < k := by linarith
  have hd : 0 < (k-1)*δ := mul_pos (by linarith) hδ
  have hdm : (k-1)*δ < k*q-δ := by linarith [mul_lt_mul_of_pos_left hδq hk]
  have ha : 0 < a := Real.sqrt_pos.mpr (hd.trans hdm)
  have hb : 0 < b := Real.sqrt_pos.mpr hd
  have hab : b < a := Real.sqrt_lt_sqrt hd.le hdm
  have ha2 : a^2=k*q-δ := Real.sq_sqrt (hd.trans hdm).le
  have hb2 : b^2=(k-1)*δ := Real.sq_sqrt hd.le
  let x := b/a
  let v := (a-b)/(a*k)
  let w := a*(a-b)/k
  let e := δ*a/b
  have hx : 0 < x := div_pos hb ha
  have hv : 0 < v := div_pos (sub_pos.mpr hab) (mul_pos ha hk)
  have hw : 0 < w := div_pos (mul_pos ha (sub_pos.mpr hab)) hk
  have he : 0 < e := div_pos (mul_pos hδ ha) hb
  have hrow : x+k*v=1 := by dsimp [x,v]; field_simp [ha.ne', hk.ne']; ring
  have hxe : x*e=δ := by dsimp [x,e]; field_simp [ha.ne', hb.ne']
  have hq : w + (1-v)*e = q := by
    dsimp [w,v,e]
    field_simp [ha.ne', hb.ne', hk.ne']
    linear_combination b * ha2 - a * hb2
  have hprod : v*w = ((a-b)/k)^2 := by dsimp [v,w]; field_simp [ha.ne', hk.ne']
  let X := twoLevel (n := n) x v
  let Y := twoLevel (n := n) (-e) (w+e)
  have hX (i j : n) : v ≤ X i j := by
    change v ≤ x*(1 : Matrix n n ℝ) i j + v*1
    by_cases hij : i=j <;> simp [Matrix.one_apply,hij,hx.le]
  have hY (i j : n) : w ≤ Y i j := by
    change w ≤ -e*(1 : Matrix n n ℝ) i j + (w+e)*1
    by_cases hij : i=j <;> simp [Matrix.one_apply,hij,he.le]
  refine ⟨X,Y,?_, fun i j ↦ hv.trans_le (hX i j), fun i j ↦ hw.trans_le (hY i j), ?_⟩
  · dsimp [X,Y]
    rw [twoLevel_mul, mul_neg, hxe]
    congr 1
    change x*(w+e) + v*(-e) + k*v*(w+e) = q
    calc
      _ = (x+k*v)*(w+e)-v*e := by ring
      _ = q := by rw [hrow]; linarith only [hq]
  · intro i j l
    change ((a-b)/k)^2 ≤ _
    rw [← hprod]
    exact mul_le_mul (hX i j) (hY j l) hw.le (hv.trans_le (hX i j)).le

end FixedGridQuantization.Depressed

module

public import FixedGridQuantization.Depressed.Columns
import Mathlib.Tactic.LinearCombination
import Mathlib.Data.Fintype.Lattice
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

@[expose] public section

open scoped BigOperators Matrix

namespace FixedGridQuantization.Depressed

variable {n : Type*} [Fintype n] [DecidableEq n] [Nonempty n]

omit [DecidableEq n] in
/-- Jensen's inequality here reduces to the reciprocal-sum inequality,
via the affine-plus-reciprocal identity in the manuscript. -/
private theorem reciprocal_jensen (u : n → ℝ) {q t : ℝ}
    (ht : 0 < t) (htq : t < q) (hd : ∀ i, t < q*u i) :
    let k : ℝ := Fintype.card n
    let a := (∑ i, u i) / k
    let f (z : ℝ) := (z-z^2)/(q*z-t)
    k * f a ≤ ∑ i, f (u i) := by
  let k : ℝ := Fintype.card n
  let a := (∑ i, u i)/k
  let f (z : ℝ) := (z-z^2)/(q*z-t)
  let c := t*(q-t)/q^2
  change k * f a ≤ ∑ i, f (u i)
  have hk : 0 < k := by dsimp [k]; exact_mod_cast Fintype.card_pos
  have hq := ht.trans htq
  have ha : k * a = ∑ i, u i := mul_div_cancel₀ _ hk.ne'
  have hs : (∑ i, (q*u i-t)) = k*(q*a-t) := by
    simp only [Finset.sum_sub_distrib, ← Finset.mul_sum, Finset.sum_const, Finset.card_univ,
      nsmul_eq_mul, ← ha]
    change q * (k * a) - k * t = _
    ring
  have hmean : 0 < q*a-t := by
    have hb := Finset.sum_pos (fun i (_ : i ∈ (Finset.univ : Finset n)) ↦ sub_pos.mpr (hd i))
      Finset.univ_nonempty
    rw [hs] at hb
    exact pos_of_mul_pos_right hb hk.le
  have hrec := Finset.sq_sum_div_le_sum_sq_div Finset.univ (fun _ : n ↦ (1 : ℝ))
    (fun i _ ↦ sub_pos.mpr (hd i))
  simp only [Finset.sum_const, Finset.card_univ, nsmul_eq_mul, mul_one, one_pow, hs] at hrec
  have hratio : k/(q*a-t) ≤ ∑ i, 1/(q*u i-t) := by
    convert hrec using 1
    change k/(q*a-t) = k^2/(k*(q*a-t))
    field_simp [hk.ne', hmean.ne']
  have he (z : ℝ) (hz : 0 < q*z-t) :
      f z = -z/q + (q-t)/q^2 + c*(1/(q*z-t)) := by
    dsimp [f, c]
    have hz' : z*q-t ≠ 0 := by simpa [mul_comm] using hz.ne'
    field_simp [hq.ne', hz.ne', hz']
    ring
  have hc : 0 ≤ c := div_nonneg (mul_nonneg ht.le (sub_nonneg.mpr htq.le)) (sq_nonneg _)
  rw [he a hmean]
  simp_rw [fun i ↦ he (u i) (sub_pos.mpr (hd i)), Finset.sum_add_distrib, div_eq_mul_inv,
    ← Finset.sum_mul, Finset.sum_neg_distrib, ← Finset.mul_sum, Finset.sum_const,
    Finset.card_univ, nsmul_eq_mul, ← ha]
  have hm := mul_le_mul_of_nonneg_left hratio hc
  simp only [div_eq_mul_inv, one_mul] at hm ⊢
  change _ ≤ -(k*a)*q⁻¹+k*(q-t)*(q^2)⁻¹+c*∑ i, (q*u i-t)⁻¹
  linarith only [hm]

omit [DecidableEq n] in
/-- The column inequalities average to the one-variable inequality before AM–GM. -/
private theorem average_constraints (u s : n → ℝ) {q δ t : ℝ}
    (hsize : 2 ≤ Fintype.card n) (hδ : 0 < δ) (hq : 0 < q) (ht : 0 < t)
    (hs : ∑ i, s i = (Fintype.card n : ℝ)) (hU : ∑ i, u i ≤ 1)
    (hc : ∀ i, 0 < u i ∧ 0 ≤ s i - (Fintype.card n : ℝ)*u i ∧ t < q*u i ∧
      δ*u i*(1-u i) ≤ (q*u i-t)*(s i-(Fintype.card n : ℝ)*u i)) :
    let k : ℝ := Fintype.card n
    let U := ∑ i, u i
    let a := U/k
    0 < 1-U ∧ δ*a*(1-a) ≤ (1-U)*(q*a-t) := by
  let k : ℝ := Fintype.card n
  let U := ∑ i, u i
  let a := U/k
  let f (z : ℝ) := (z-z^2)/(q*z-t)
  change 0 < 1-U ∧ δ*a*(1-a) ≤ (1-U)*(q*a-t)
  have hk2 : 2 ≤ k := by dsimp [k]; exact_mod_cast hsize
  have hk : 0 < k := by linarith
  have hUk : U ≤ 1 := hU
  have ha1 : a < 1 := (div_lt_one hk).mpr (by linarith)
  have ha : 0 < a := div_pos (Finset.sum_pos (fun i _ ↦ (hc i).1) Finset.univ_nonempty) hk
  have hka : k*a=U := mul_div_cancel₀ _ hk.ne'
  have hd (i : n) : 0 < q*u i-t := sub_pos.mpr (hc i).2.2.1
  have hmean : t < q*a := by
    have h := Finset.sum_lt_sum_of_nonempty Finset.univ_nonempty (fun i _ ↦ (hc i).2.2.1)
    simp only [Finset.sum_const, Finset.card_univ, nsmul_eq_mul, ← Finset.mul_sum] at h
    change k*t < q*U at h
    apply lt_of_mul_lt_mul_left (a := k) _ hk.le
    linarith only [show k*(q*a) = q*U by rw [← hka]; ring, h]
  have hq' : t < q := hmean.trans (by simpa using mul_lt_mul_of_pos_left ha1 hq)
  have hj : k * f a ≤ ∑ i, f (u i) := reciprocal_jensen u ht hq' (fun i ↦ (hc i).2.2.1)
  have heach (i : n) : δ * f (u i) ≤ s i - k*u i := by
    dsimp [f]
    rw [← mul_div_assoc]
    apply (div_le_iff₀ (hd i)).mpr
    linarith only [(hc i).2.2.2]
  have hsum := Finset.sum_le_sum (fun i (_ : i ∈ (Finset.univ : Finset n)) ↦ heach i)
  simp only [← Finset.mul_sum, Finset.sum_sub_distrib, hs] at hsum
  have hb : δ*f a ≤ 1-U := by
    apply le_of_mul_le_mul_left (a := k) _ hk
    have htotal := (mul_le_mul_of_nonneg_left hj hδ.le).trans hsum
    change δ * (k * f a) ≤ k - k * U at htotal
    linarith only [htotal]
  dsimp [f] at hb
  rw [← mul_div_assoc] at hb
  have hmul := (div_le_iff₀ (sub_pos.mpr hmean)).mp hb
  have hfin : δ*a*(1-a) ≤ (1-U)*(q*a-t) := by linarith only [hmul]
  refine ⟨?_, hfin⟩
  exact pos_of_mul_pos_left ((mul_pos (mul_pos hδ ha) (sub_pos.mpr ha1)).trans_le hfin)
    (sub_nonneg.mpr hmean.le)

/-- Optimizing in x=1−U amounts to the single square
(√m x−√d)²≥0, with equality at x=√d/√m. -/
private theorem optimize {k U q δ t : ℝ} (hk : 0 < k) (hx : 0 < 1-U)
    (hm : 0 ≤ k*q-δ) (hd : 0 ≤ (k-1)*δ)
    (hb : δ*(U/k)*(1-U/k) ≤ (1-U)*(q*(U/k)-t)) :
    t ≤ ((√(k*q-δ)-√((k-1)*δ))/k)^2 := by
  let x := 1-U
  let m := k*q-δ
  let d := (k-1)*δ
  have hpoly : k^2*t*x ≤ (m+d)*x-m*x^2-d := by
    field_simp [hk.ne'] at hb
    dsimp [x,m,d]
    linarith only [hb]
  have hsquare : 0 ≤ m*x^2+d-2*√m*√d*x := by
    calc
      0 ≤ (√m*x-√d)^2 := sq_nonneg _
      _ = _ := by
        linear_combination x^2 * Real.sq_sqrt hm + Real.sq_sqrt hd
  have hbnd : k^2*t ≤ (√m-√d)^2 := by
    apply le_of_mul_le_mul_right (a := x) _ hx
    linear_combination hpoly + hsquare - x * Real.sq_sqrt hm - x * Real.sq_sqrt hd
  rw [div_pow]
  apply (le_div_iff₀ (sq_pos_of_pos hk)).mpr
  rw [mul_comm t]
  exact hbnd

theorem factor_bound {q δ t : ℝ} (hsize : 2 ≤ Fintype.card n)
    (hδ : 0 < δ) (hδq : δ < q) (X Y : Matrix n n ℝ) (hXY : X*Y = twoLevel (-δ) q)
    (hX : Above X 0) (hY : Above Y 0) (ht : ∀ i j l, t ≤ X i j * Y j l) :
    let k : ℝ := Fintype.card n
    t ≤ ((√(k*q-δ)-√((k-1)*δ))/k)^2 := by
  let k : ℝ := Fintype.card n
  have hk2 : 2 ≤ k := by dsimp [k]; exact_mod_cast hsize
  have hk : 0 < k := by linarith
  by_cases ht' : 0 < t
  · have hq := hδ.trans hδq
    have hm : 0 < k*q-δ := by nlinarith [mul_nonneg (show 0 ≤ k-1 by linarith) hq.le]
    obtain ⟨A,C,hAC,hA,hrows,hC,hflo⟩ := normalize X Y hX hY hm (by dsimp [k]; ring) hXY ht
    obtain ⟨u,s,hs,hU,hc⟩ := column_constraints A C hsize hδ hδq hAC hA hrows hC hflo
    obtain ⟨hx,hb⟩ := average_constraints u s hsize hδ hq ht' hs hU hc
    exact optimize hk hx hm.le (mul_nonneg (by linarith) hδ.le) hb
  · exact (le_of_not_gt ht').trans (sq_nonneg _)

end FixedGridQuantization.Depressed

module

public import FixedGridQuantization.Determinant.Symmetric
import Mathlib.Data.Fintype.Lattice
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

@[expose] public section

open scoped BigOperators Matrix

namespace FixedGridQuantization.Depressed

variable {n : Type*} [Fintype n] [DecidableEq n] [Nonempty n]

/-- Balance each inner channel using the corresponding right-factor row sum.
The second normalized factor here is the manuscript's mB, so the channel
products and the target itself are preserved. -/
theorem normalize (X Y : Matrix n n ℝ) (hX : Above X 0) (hY : Above Y 0)
    {q δ t m : ℝ} (hm : 0 < m) (hrow : -δ + (Fintype.card n : ℝ) * q = m)
    (hXY : X * Y = twoLevel (-δ) q) (ht : ∀ i j l, t ≤ X i j * Y j l) :
    ∃ A C : Matrix n n ℝ, A * C = twoLevel (-δ) q ∧ Above A 0 ∧
      (∀ i, ∑ j, A i j = 1) ∧ (∀ i, ∑ j, C i j = m) ∧
      (∀ i j l, t ≤ A i j * C j l) := by
  let y (j : n) := ∑ l, Y j l
  have hy (j) : 0 < y j := Finset.sum_pos (fun l _ ↦ hY j l) Finset.univ_nonempty
  let A : Matrix n n ℝ := Matrix.of fun i j ↦ X i j * y j / m
  let C : Matrix n n ℝ := Matrix.of fun j l ↦ m * Y j l / y j
  have he (i j l : n) : A i j * C j l = X i j * Y j l := by
    change X i j * y j / m * (m * Y j l / y j) = _
    field_simp [hm.ne', (hy j).ne']
  refine ⟨A, C, ?_, fun i j ↦ div_pos (mul_pos (hX i j) (hy j)) hm, ?_, ?_,
    fun i j l ↦ (ht i j l).trans_eq (he i j l).symm⟩
  · rw [← hXY]
    ext i l
    exact Finset.sum_congr rfl fun j _ ↦ he i j l
  · intro i
    have h : ∑ j, X i j * y j = m := by
      calc
        _ = ∑ j, ∑ l, X i j * Y j l := Finset.sum_congr rfl fun j _ ↦ Finset.mul_sum ..
        _ = ∑ l, (X * Y) i l := Finset.sum_comm
        _ = m := by rw [hXY, twoLevel_rowSum, hrow]
    change ∑ j, X i j * y j / m = 1
    simp only [div_eq_mul_inv, ← Finset.sum_mul, h, mul_inv_cancel₀ hm.ne']
  · intro i
    change ∑ j, m * Y i j / y i = m
    simp only [div_eq_mul_inv, ← Finset.sum_mul, ← Finset.mul_sum]
    change m * y i * (y i)⁻¹ = m
    rw [mul_assoc, mul_inv_cancel₀ (hy i).ne', mul_one]

omit [Nonempty n] in
/-- For the manuscript's A and C=mB, the identity C=qJ−δA⁻¹ gives
CA=qJA−δI. Its diagonal and the row sums of C suffice in the floor estimate. -/
private theorem reverse_diagonal (A C : Matrix n n ℝ) {q δ : ℝ}
    (hAC : A * C = twoLevel (-δ) q) (hunit : IsUnit (twoLevel (n := n) (-δ) q).det)
    (hrow : ∀ i, ∑ j, A i j = 1) (i : n) :
    ∑ j, C i j * A j i = q * (∑ j, A j i) - δ := by
  let J : Matrix n n ℝ := Matrix.of fun _ _ ↦ 1
  have hAj : A * J = J := by
    ext a b
    simpa [Matrix.mul_apply, J] using hrow a
  have hA : IsUnit A.det := by
    rw [← hAC, Matrix.det_mul] at hunit
    exact isUnit_of_mul_isUnit_left hunit
  have hiJ : A⁻¹ * J = J := by
    nth_rw 1 [← hAj]
    rw [Matrix.nonsing_inv_mul_cancel_left _ _ hA]
  have hC : C = -δ • A⁻¹ + q • J := by
    calc
      C = A⁻¹ * (A * C) := (Matrix.nonsing_inv_mul_cancel_left _ _ hA).symm
      _ = _ := by
        rw [hAC]
        change A⁻¹ * (-δ • 1 + q • J) = _
        rw [Matrix.mul_add, Matrix.mul_smul, Matrix.mul_smul, Matrix.mul_one, hiJ]
  change (C * A) i i = _
  rw [hC, Matrix.add_mul, Matrix.smul_mul, Matrix.smul_mul, Matrix.nonsing_inv_mul _ hA]
  simp [Matrix.add_apply, Matrix.mul_apply, J, sub_eq_add_neg, add_comm]

/-- The column floors and sums satisfy the manuscript's rational lower bound,
in a denominator-free form. This uses the same shifted nonnegative column
as the inverse-row proof. -/
theorem column_constraints (A C : Matrix n n ℝ) {q δ t : ℝ}
    (hsize : 2 ≤ Fintype.card n) (hδ : 0 < δ) (hδq : δ < q)
    (hAC : A * C = twoLevel (-δ) q) (hA : Above A 0)
    (hrow : ∀ i, ∑ j, A i j = 1)
    (hC : ∀ i, ∑ j, C i j = (Fintype.card n : ℝ) * q - δ)
    (ht : ∀ i j l, t ≤ A i j * C j l) :
    let k : ℝ := Fintype.card n
    ∃ u s : n → ℝ, (∑ i, s i) = k ∧ (∑ i, u i) ≤ 1 ∧
      ∀ i, 0 < u i ∧ 0 ≤ s i - k * u i ∧ t < q * u i ∧
        δ * u i * (1 - u i) ≤ (q * u i - t) * (s i - k * u i) := by
  let k : ℝ := Fintype.card n
  have hk : 2 ≤ k := by dsimp [k]; exact_mod_cast hsize
  have hq := hδ.trans hδq
  have hm : 0 < -δ + k * q := by nlinarith [mul_nonneg (show 0 ≤ k-1 by linarith) hq.le]
  have hunit : IsUnit (twoLevel (n := n) (-δ) q).det := by
    rw [twoLevel_det _ _ (neg_ne_zero.mpr hδ.ne')]
    exact isUnit_iff_ne_zero.mpr (mul_ne_zero hm.ne' (pow_ne_zero _ (neg_ne_zero.mpr hδ.ne')))
  choose b hb using fun j : n ↦ Finite.exists_min (fun i ↦ A i j)
  let u (j : n) := A (b j) j
  let s (j : n) := ∑ l, A l j
  let i₀ : n := Classical.choice inferInstance
  have hU : ∑ i, u i ≤ 1 := (Finset.sum_le_sum (fun j _ ↦ hb j i₀)).trans_eq (hrow i₀)
  have hpos (i) : 0 < u i := hA _ _
  refine ⟨u, s, ?_, hU, ?_⟩
  · dsimp [s]
    rw [Finset.sum_comm]
    simp [hrow]
  · intro i
    have hsub : ∑ j, (A j i - u i) = s i - k * u i := by
      simp [Finset.sum_sub_distrib, k, s]
    have hnon : 0 ≤ s i - k * u i := hsub ▸ Finset.sum_nonneg (fun j _ ↦ sub_nonneg.mpr (hb i j))
    have hshift : ∑ j, C i j * (A j i - u i) = q*s i - δ - (k*q-δ)*u i := by
      simp_rw [mul_sub, Finset.sum_sub_distrib, ← Finset.sum_mul]
      rw [hC, reverse_diagonal A C hAC hunit hrow]
    have hdot : t * (s i - k*u i) ≤ u i * (q*s i - δ - (k*q-δ)*u i) := by
      rw [← hsub, ← hshift, Finset.mul_sum, Finset.mul_sum]
      apply Finset.sum_le_sum
      intro j _
      rw [← mul_assoc]
      exact mul_le_mul_of_nonneg_right (ht (b i) i j) (sub_nonneg.mpr (hb i j))
    have hc : δ * u i * (1-u i) ≤ (q*u i-t)*(s i-k*u i) := by linarith only [hdot]
    have : Nontrivial n := Fintype.one_lt_card_iff_nontrivial.mp (by omega)
    obtain ⟨j, hji⟩ := exists_ne i
    have hlt : u i < 1 := by
      have hsum : u i + u j ≤ ∑ l, u l := by
        have hsubset : ({i,j} : Finset n) ⊆ Finset.univ := Finset.subset_univ _
        simpa [hji.symm] using Finset.sum_le_sum_of_subset_of_nonneg hsubset
          (f := u) (fun l _ _ ↦ (hpos l).le)
      linarith [hpos j]
    have hprod := (mul_pos (mul_pos hδ (hpos i)) (sub_pos.mpr hlt)).trans_le hc
    exact ⟨hpos i, hnon, by
      by_contra! h
      exact (not_lt_of_ge (mul_nonpos_of_nonpos_of_nonneg (sub_nonpos.mpr h) hnon)) hprod, hc⟩

end FixedGridQuantization.Depressed

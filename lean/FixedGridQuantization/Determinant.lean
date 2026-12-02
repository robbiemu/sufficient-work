module

public import FixedGridQuantization.Determinant.NormalizedFactors
import Mathlib.Data.Fintype.Lattice
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! The all-dimensional determinant floor for positive exact square factorizations. -/

@[expose] public section

open scoped BigOperators Matrix

namespace FixedGridQuantization

variable {n : Type*} [Fintype n] [DecidableEq n] [Nonempty n]

noncomputable def averageRowSum (K : Matrix n n ℝ) : ℝ :=
  (∑ i, ∑ j, K i j) / Fintype.card n

omit [DecidableEq n] [Nonempty n] in
private theorem sum_mul_by_channels (X Y : Matrix n n ℝ) :
    (∑ i, ∑ l, (X * Y) i l) = ∑ j, (∑ i, X i j) * (∑ l, Y j l) := by
  simp only [Matrix.mul_apply]
  calc
    ∑ i, ∑ l, ∑ j, X i j * Y j l = ∑ i, ∑ j, ∑ l, X i j * Y j l :=
      Finset.sum_congr rfl fun _ _ ↦ Finset.sum_comm
    _ = ∑ j, ∑ i, ∑ l, X i j * Y j l := Finset.sum_comm
    _ = _ := by
      refine Finset.sum_congr rfl fun j _ ↦ ?_
      rw [Finset.sum_mul]
      exact Finset.sum_congr rfl fun i _ ↦ (Finset.mul_sum ..).symm

/-- The determinant bound without prescribed row sums from GaugeFloors.
Here the argument of the right-hand side is the average row sum of the product. -/
theorem positiveFactors_det_bound (X Y : Matrix n n ℝ) (hX : Above X 0) (hY : Above Y 0)
    {t : ℝ} (ht : 0 ≤ t) (hfloor : ∀ i j l, t ≤ X i j * Y j l) :
    let k : ℝ := Fintype.card n
    let s := averageRowSum (X * Y)
    k * √t ≤ √s ∧
      |(X * Y).det| ≤ s * (√s - k * √t) ^ (2 * (Fintype.card n - 1)) := by
  let x (j : n) := ∑ i, X i j
  let y (j : n) := ∑ l, Y j l
  have hx (j : n) : 0 < x j := Finset.sum_pos (fun i _ ↦ hX i j) Finset.univ_nonempty
  have hy (j : n) : 0 < y j := Finset.sum_pos (fun l _ ↦ hY j l) Finset.univ_nonempty
  let d (j : n) := x j * y j
  have hd (j : n) : 0 < d j := mul_pos (hx j) (hy j)
  let P : Matrix n n ℝ := Matrix.of fun i j ↦ X i j / x j
  let B : Matrix n n ℝ := Matrix.of fun j l ↦ Y j l / y j
  have hP : RowStochastic Pᵀ := by
    apply Matrix.mem_rowStochastic_iff_sum.mpr
    refine ⟨fun j i ↦ div_nonneg (hX i j).le (hx j).le, fun j ↦ ?_⟩
    change (∑ i, X i j / x j) = 1
    simp only [div_eq_mul_inv, ← Finset.sum_mul]
    exact mul_inv_cancel₀ (hx j).ne'
  have hB : RowStochastic B := by
    apply Matrix.mem_rowStochastic_iff_sum.mpr
    refine ⟨fun j l ↦ div_nonneg (hY j l).le (hy j).le, fun j ↦ ?_⟩
    change (∑ l, Y j l / y j) = 1
    simp only [div_eq_mul_inv, ← Finset.sum_mul]
    exact mul_inv_cancel₀ (hy j).ne'
  have hPmin (j : n) : ∃ i, ∀ l, P i j ≤ P l j := Finite.exists_min (fun i ↦ P i j)
  have hBmin (j : n) : ∃ l, ∀ i, B j l ≤ B j i := Finite.exists_min (fun l ↦ B j l)
  choose iP hiP using hPmin
  choose iB hiB using hBmin
  let u (j : n) := P (iP j) j
  let v (j : n) := B j (iB j)
  have hu (j : n) : 0 ≤ u j := hP.1 j (iP j)
  have hv (j : n) : 0 ≤ v j := hB.1 j (iB j)
  have huv (j : n) : t ≤ d j * u j * v j := by
    have he : d j * u j * v j = X (iP j) j * Y j (iB j) := by
      change x j * y j * (X (iP j) j / x j) * (Y j (iB j) / y j) = _
      field_simp [(hx j).ne', (hy j).ne']
    rw [he]
    exact hfloor (iP j) j (iB j)
  have hXeq : X = P * Matrix.diagonal x := by
    ext i j
    rw [Matrix.mul_diagonal]
    change X i j = (X i j / x j) * x j
    exact (div_mul_cancel₀ (X i j) (hx j).ne').symm
  have hYeq : Y = Matrix.diagonal y * B := by
    ext j l
    rw [Matrix.diagonal_mul]
    change Y j l = y j * (Y j l / y j)
    exact (mul_div_cancel₀ (Y j l) (hy j).ne').symm
  have hXY : X * Y = P * Matrix.diagonal d * B := by
    calc
      _ = (P * Matrix.diagonal x) * (Matrix.diagonal y * B) := by rw [← hXeq, ← hYeq]
      _ = (P * (Matrix.diagonal x * Matrix.diagonal y)) * B := by simp only [Matrix.mul_assoc]
      _ = _ := by rw [Matrix.diagonal_mul_diagonal]
  have hmean : (∑ j, d j) / Fintype.card n = averageRowSum (X * Y) := by
    unfold averageRowSum
    rw [sum_mul_by_channels]
  have hbound := normalizedFactors_det_bound P B hP hB d u v hd hu hv
    (fun i j ↦ hiP j i) (fun j l ↦ hiB j l) ht huv
  dsimp only at hbound ⊢
  rw [hmean, ← hXY] at hbound
  exact hbound

omit [DecidableEq n] in
theorem averageRowSum_eq_of_rows (K : Matrix n n ℝ) (m : ℝ)
    (hrows : ∀ i, ∑ j, K i j = m) : averageRowSum K = m := by
  have hcard : (Fintype.card n : ℝ) ≠ 0 := by exact_mod_cast Fintype.card_ne_zero
  unfold averageRowSum
  simp [hrows, hcard, mul_div_cancel_left₀]

/-- The polynomial form of the fixed-axis constant-row-sum bound. -/
theorem constantRows_det_bound (X Y : Matrix n n ℝ) (hX : Above X 0) (hY : Above Y 0)
    {t m : ℝ} (ht : 0 ≤ t) (hfloor : ∀ i j l, t ≤ X i j * Y j l)
    (hrows : ∀ i, ∑ j, (X * Y) i j = m) :
    (Fintype.card n : ℝ) * √t ≤ √m ∧
      |(X * Y).det| ≤ m * (√m - (Fintype.card n : ℝ) * √t) ^ (2 * (Fintype.card n - 1)) := by
  simpa only [averageRowSum_eq_of_rows _ m hrows] using positiveFactors_det_bound X Y hX hY ht hfloor

end FixedGridQuantization

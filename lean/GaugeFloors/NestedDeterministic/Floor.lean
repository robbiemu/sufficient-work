module

public import GaugeFloors.NestedDeterministic.Basis
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! A decreasing nonnegative list in the nested basis yields a symmetric factor with
the manuscript's entrywise floor. In an off-diagonal entry the only negative contrast
product occurs at the split separating the two coordinates. Subtracting the eigenvalue
at that split leaves a nonnegative contribution from every remaining contrast. -/

@[expose] public section

namespace GaugeFloors.NestedDeterministic

open Matrix Finset
open scoped BigOperators

variable {n : ℕ}

noncomputable def factor (values : Fin (n+1) → ℝ) : Matrix (Fin (n+1)) (Fin (n+1)) ℝ :=
  basisMatrix n * diagonal values * (basisMatrix n)ᵀ

theorem factor_entry (values : Fin (n+1) → ℝ) (i j : Fin (n+1)) :
    factor values i j = ∑ k, values k * (basisMatrix n i k * basisMatrix n j k) := by
  rw [factor, Matrix.mul_apply]
  simp only [Matrix.mul_diagonal, Matrix.transpose_apply]
  exact Finset.sum_congr rfl fun _ _ ↦ by ring

theorem factor_symmetric (values : Fin (n+1) → ℝ) (i j : Fin (n+1)) :
    factor values i j = factor values j i := by
  simp only [factor_entry, mul_comm (basisMatrix n i _) (basisMatrix n j _)]

private theorem tail_correction (values : Fin (n+1) → ℝ) (hs : Antitone values)
    (a k : Fin n) (j : Fin (n+1)) (hj : a.castSucc < j) :
    0 ≤ (values k.succ - values a.succ) *
      (basisMatrix n a.castSucc k.succ * basisMatrix n j k.succ) := by
  rcases lt_trichotomy k a with h | rfl | h
  · have hka : k.castSucc < a.castSucc := Fin.castSucc_lt_castSucc_iff.mpr h
    have hkj := hka.trans hj
    have val (l : Fin (n+1)) (hl : k.castSucc < l) :
        basisMatrix n l k.succ = (-1)/length k.succ := by
      simp [basisMatrix, column, contrast, hl.ne', hl]
    rw [val _ hka, val _ hkj]
    exact mul_nonneg (sub_nonneg.mpr (hs (Fin.succ_le_succ_iff.mpr h.le))) (mul_self_nonneg _)
  · simp
  · have hak : a.castSucc < k.castSucc := Fin.castSucc_lt_castSucc_iff.mpr h
    simp [basisMatrix, column, contrast, hak.ne, not_lt_of_ge hak.le]

private theorem off_diagonal_floor [NeZero n] (values : Fin (n+1) → ℝ)
    (hs : Antitone values) (i j : Fin (n+1)) (hij : i < j) :
    (values 0 - values (0 : Fin n).succ) / (n+1 : ℝ) ≤ factor values i j := by
  let a : Fin n := ⟨i.val, by omega⟩
  have hai : a.castSucc = i := rfl
  let w (k : Fin (n+1)) := basisMatrix n i k * basisMatrix n j k
  have hu : w 0 = 1 / (n+1 : ℝ) := uniform_product i j
  have ho : w 0 + ∑ k : Fin n, w k.succ = 0 := by
    have h := congrArg (fun A : Matrix (Fin (n+1)) (Fin (n+1)) ℝ ↦ A i j) (basis_rows n)
    simpa [Matrix.mul_apply, Matrix.one_apply, hij.ne, w, Fin.sum_univ_succ] using h
  have hc : 0 ≤ ∑ k : Fin n, (values k.succ - values a.succ) * w k.succ :=
    Finset.sum_nonneg fun k _ ↦ by
      simpa only [w, ← hai] using tail_correction values hs a k j (hai ▸ hij)
  simp_rw [sub_mul, Finset.sum_sub_distrib, ← Finset.mul_sum] at hc
  rw [show (∑ k : Fin n, w k.succ) = -w 0 by linarith only [ho]] at hc
  have ha : values a.succ ≤ values (0 : Fin n).succ := hs (Fin.succ_le_succ_iff.mpr a.zero_le)
  have hlo := mul_le_mul_of_nonneg_right ha (show 0 ≤ w 0 by rw [hu]; positivity)
  rw [factor_entry, Fin.sum_univ_succ]
  change _ ≤ values 0 * w 0 + ∑ k : Fin n, values k.succ * w k.succ
  rw [div_eq_mul_one_div, ← hu]
  linarith only [hc, hlo]

/-- Every coefficient is bounded below by the contribution of the first spectral gap divided by
the dimension, with a non-strict bound allowing repeated or zero eigenvalues. -/
theorem factor_floor [NeZero n] (values : Fin (n+1) → ℝ)
    (hs : Antitone values) (hp : ∀ k, 0 ≤ values k) (i j : Fin (n+1)) :
    (values 0 - values (0 : Fin n).succ) / (n+1 : ℝ) ≤ factor values i j := by
  rcases lt_trichotomy i j with h | rfl | h
  · exact off_diagonal_floor values hs i j h
  · rw [factor_entry, Fin.sum_univ_succ, uniform_product, div_eq_mul_one_div]
    have ht := Finset.sum_nonneg (s := Finset.univ) (fun k (_ : k ∈ (Finset.univ : Finset (Fin n))) ↦
      mul_nonneg (hp k.succ) (mul_self_nonneg (basisMatrix n i k.succ)))
    linarith only [ht, mul_nonneg (hp (0 : Fin n).succ) (show 0 ≤ 1 / (n+1 : ℝ) by positivity)]
  · rw [factor_symmetric values i j]
    exact off_diagonal_floor values hs j i h

end GaugeFloors.NestedDeterministic

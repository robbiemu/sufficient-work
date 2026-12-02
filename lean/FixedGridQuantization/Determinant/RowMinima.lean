module

public import FixedGridQuantization.Determinant.RowStochastic
import Mathlib.Data.Finset.Powerset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Expand a determinant along the common uniform component of each stochastic row. -/

@[expose] public section

open scoped BigOperators

namespace FixedGridQuantization

variable {n : Type*} [Fintype n] [DecidableEq n]

private def choiceRows (P : Matrix n n ℝ) (s : Finset n) : Matrix n n ℝ :=
  s.piecewise (fun _ _ ↦ 1) P

private def rowWeights (v d : n → ℝ) (s : Finset n) : n → ℝ :=
  s.piecewise v d

private theorem det_expansion (P : Matrix n n ℝ) (v d : n → ℝ) :
    (Matrix.of fun i j ↦ v i + d i * P i j).det =
      ∑ s : Finset n, (∏ i, rowWeights v d s i) * (choiceRows P s).det := by
  classical
  let A : Matrix n n ℝ := Matrix.of fun i _ ↦ v i
  let B : Matrix n n ℝ := Matrix.of fun i j ↦ d i * P i j
  have hAB : (Matrix.of fun i j ↦ v i + d i * P i j) = A + B := rfl
  rw [hAB]
  have hadd := (Matrix.detRowAlternating (R := ℝ) (n := n)).toMultilinearMap.map_add_univ
    (fun i j ↦ A i j) (fun i j ↦ B i j)
  change Matrix.det (A + B) = ∑ s : Finset n, Matrix.det (s.piecewise A B) at hadd
  rw [hadd]
  refine Finset.sum_congr rfl fun s _ ↦ ?_
  have hchoice : s.piecewise A B = Matrix.diagonal (rowWeights v d s) * choiceRows P s := by
    ext i j
    rw [Matrix.diagonal_mul]
    by_cases hi : i ∈ s <;> simp [hi, A, B, rowWeights, choiceRows, Finset.piecewise]
  rw [hchoice, Matrix.det_mul, Matrix.det_diagonal]

private theorem choiceRows_det_eq_zero (P : Matrix n n ℝ) {s : Finset n}
    (h : 1 < s.card) : (choiceRows P s).det = 0 := by
  have hnot := mt Finset.card_le_one.mpr (not_le.mpr h)
  push Not at hnot
  obtain ⟨i, hi, j, hj, hij⟩ := hnot
  apply Matrix.det_zero_of_row_eq hij
  simp [choiceRows, Finset.piecewise, hi, hj]

/-- The determinant expansion gives the sum of the zero-common-row term and
the one-common-row terms. Every term with two common rows vanishes. -/
theorem abs_det_rowMixture_le (P : Matrix n n ℝ) (hP : RowStochastic P) (v d : n → ℝ)
    (hv : ∀ i, 0 ≤ v i) (hd : ∀ i, 0 ≤ d i) :
    |(Matrix.of fun i j ↦ v i + d i * P i j).det| ≤
      (∏ i, d i) + ∑ i, v i * ∏ j ∈ Finset.univ.erase i, d j := by
  classical
  let f (s : Finset n) := (∏ i, rowWeights v d s i) * (choiceRows P s).det
  let singletons : Finset (Finset n) := Finset.univ.image fun i : n ↦ ({i} : Finset n)
  let good : Finset (Finset n) := insert ∅ singletons
  have hzero (s : Finset n) (hs : s ∉ good) : f s = 0 := by
    have hcard : 1 < s.card := by
      by_contra! hc
      rcases Nat.eq_zero_or_pos s.card with h | h
      · have hs' : s = ∅ := Finset.card_eq_zero.mp h
        exact hs (by simp [good, hs'])
      · obtain ⟨i, hi⟩ := Finset.card_eq_one.mp (le_antisymm hc h)
        exact hs (by simp [good, singletons, hi, Finset.mem_image])
    dsimp [f]
    rw [choiceRows_det_eq_zero P hcard, mul_zero]
  have hgood : (∑ s ∈ good, f s) = ∑ s, f s :=
    Finset.sum_subset (Finset.subset_univ _) fun s _ hs ↦ hzero s hs
  have hempty : (∅ : Finset n) ∉ singletons := by
    simp [singletons, Finset.mem_image, eq_comm]
  have singletonWeight (i : n) :
      ∏ j, rowWeights v d {i} j = v i * ∏ j ∈ Finset.univ.erase i, d j := by
    rw [← Finset.mul_prod_erase _ _ (Finset.mem_univ i)]
    have hself : rowWeights v d {i} i = v i := by simp [rowWeights, Finset.piecewise]
    rw [hself]
    congr 1
    refine Finset.prod_congr rfl fun j hj ↦ ?_
    simp [rowWeights, Finset.piecewise, (Finset.mem_erase.mp hj).1]
  have singletonChoice (i : n) : choiceRows P {i} = P.updateRow i (fun _ ↦ 1) := by
    ext j l
    by_cases hj : j = i <;> simp [choiceRows, Finset.piecewise, Matrix.updateRow_apply, hj]
  have hdetEmpty : |f ∅| ≤ ∏ i, d i := by
    have hchoice : choiceRows P ∅ = P := by
      ext i j
      simp [choiceRows, Finset.piecewise]
    have hweights : rowWeights v d ∅ = d := by ext; simp [rowWeights, Finset.piecewise]
    have hn : 0 ≤ ∏ i, d i := Finset.prod_nonneg fun i _ ↦ hd i
    dsimp only [f]
    rw [hchoice, hweights, abs_mul, abs_of_nonneg hn]
    simpa using mul_le_mul_of_nonneg_left (rowStochastic_abs_det_le_one P hP) hn
  have hdetSingle (i : n) : |f {i}| ≤ v i * ∏ j ∈ Finset.univ.erase i, d j := by
    have hn : 0 ≤ v i * ∏ j ∈ Finset.univ.erase i, d j :=
      mul_nonneg (hv i) (Finset.prod_nonneg fun j _ ↦ hd j)
    dsimp only [f]
    rw [singletonWeight, singletonChoice, abs_mul, abs_of_nonneg hn]
    simpa using mul_le_mul_of_nonneg_left (rowStochastic_abs_det_update_ones_le_one P hP i) hn
  rw [det_expansion]
  change |∑ s, f s| ≤ _
  calc
    |∑ s, f s| = |∑ s ∈ good, f s| := congrArg abs hgood.symm
    _ ≤ ∑ s ∈ good, |f s| := Finset.abs_sum_le_sum_abs _ _
    _ = |f ∅| + ∑ i, |f {i}| := by
      dsimp [good]
      rw [Finset.sum_insert hempty]
      congr 1
      apply Finset.sum_image
      intro i _ j _ hij
      simpa using hij
    _ ≤ _ := add_le_add hdetEmpty (Finset.sum_le_sum fun i _ ↦ hdetSingle i)

/-- Exact coefficient of the bound after substituting the stochastic row sums. -/
theorem rowMixture_bound_eq_mean_erase_products [Nonempty n] (v : n → ℝ) :
    let k : ℝ := Fintype.card n
    let d (i : n) := 1 - k * v i
    (∏ i, d i) + (∑ i, v i * ∏ j ∈ Finset.univ.erase i, d j) =
      (∑ i, ∏ j ∈ Finset.univ.erase i, d j) / k := by
  dsimp only
  let k : ℝ := Fintype.card n
  let d (i : n) := 1 - k * v i
  change (∏ i, d i) + (∑ i, v i * ∏ j ∈ Finset.univ.erase i, d j) =
    (∑ i, ∏ j ∈ Finset.univ.erase i, d j) / k
  have hk : k ≠ 0 := by
    dsimp [k]
    exact_mod_cast Fintype.card_ne_zero
  apply (eq_div_iff hk).mpr
  rw [add_mul, Finset.sum_mul]
  have hprod (i : n) : ∏ j, d j = d i * ∏ j ∈ Finset.univ.erase i, d j :=
    (Finset.mul_prod_erase _ _ (Finset.mem_univ i)).symm
  have hcount : (∏ i, d i) * k = ∑ i : n, (∏ j, d j) := by simp [k, mul_comm]
  rw [hcount, ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun i _ ↦ ?_
  rw [hprod i]
  dsimp only [d]
  ring

end FixedGridQuantization

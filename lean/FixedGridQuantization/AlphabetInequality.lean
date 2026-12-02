module

public import FixedGridQuantization.AlphabetInequality.VectorGap
public import FixedGridQuantization.Channels
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-! The unit-ternary alphabet inequality in every dimension. -/

@[expose] public section

open scoped BigOperators

namespace FixedGridQuantization

open AlphabetInequality

variable {n : Type*} [Fintype n] [Nonempty n]

/-- The squared Frobenius rank-one deficit controls the sum of its diagonal entries. -/
theorem ternary_rankOne_alphabet_inequality (u v : n → ℝ)
    (hu : TernaryVector u) (hv : TernaryVector v) :
    (3 / 4 : ℝ) * (Fintype.card n : ℝ) * (∑ i, (1 - u i * v i)) ≤
      ∑ i, ∑ j, (1 - u i * v j) ^ 2 := by
  let k : ℝ := Fintype.card n
  have hk : k ≠ 0 := by dsimp [k]; exact_mod_cast Fintype.card_ne_zero
  have hsum (a b : n → ℝ) : (∑ i, ∑ j, a i * b j) = (∑ i, a i) * (∑ j, b j) := by
    rw [Finset.sum_mul]
    exact Finset.sum_congr rfl fun i _ ↦ (Finset.mul_sum ..).symm
  have hdiag : (∑ i, (1 - u i * v i)) = k - ∑ i, u i * v i := by
    simp [Finset.sum_sub_distrib, k]
  have hnorm :
      (∑ i, ∑ j, (1 - u i * v j) ^ 2) =
        k ^ 2 - 2 * (∑ i, u i) * (∑ j, v j) + (∑ i, u i ^ 2) * (∑ j, v j ^ 2) := by
    calc
      _ = ∑ i, ∑ j, (1 - 2 * (u i * v j) + (u i ^ 2 * v j ^ 2)) := by
        refine Finset.sum_congr rfl fun i _ ↦ Finset.sum_congr rfl fun j _ ↦ ?_
        ring
      _ = k ^ 2 - 2 * (∑ i, ∑ j, u i * v j) + ∑ i, ∑ j, u i ^ 2 * v j ^ 2 := by
        simp_rw [Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum]
        simp [k, pow_two]
      _ = _ := by rw [hsum u v, hsum (fun i ↦ u i ^ 2) (fun j ↦ v j ^ 2)]; ring
  have hb : 0 ≤ (k ^ 2 / 4) * vectorGap u v :=
    mul_nonneg (div_nonneg (sq_nonneg _) (by norm_num)) (vectorGap_nonneg u v hu hv)
  have hEq : (∑ i, ∑ j, (1 - u i * v j) ^ 2) -
      (3 / 4 : ℝ) * k * (∑ i, (1 - u i * v i)) = (k ^ 2 / 4) * vectorGap u v := by
    rw [hnorm, hdiag]
    unfold vectorGap deficitMoment avg
    change _ = (k ^ 2 / 4) * (1 - 8 * ((∑ i, u i) / k) * ((∑ j, v j) / k) +
      4 * ((∑ i, u i ^ 2) / k) * ((∑ j, v j ^ 2) / k) + 3 * ((∑ i, u i * v i) / k))
    field_simp [hk]
    ring
  apply sub_nonneg.mp
  change 0 ≤ (∑ i, ∑ j, (1 - u i * v j) ^ 2) - (3 / 4 : ℝ) * k * (∑ i, (1 - u i * v i))
  rw [hEq]
  exact hb

omit [Nonempty n] in
private theorem reorder_three_sums (D : n → n → n → ℝ) :
    (∑ l, ∑ i, ∑ j, D l i j) = ∑ i, ∑ j, ∑ l, D l i j := by
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun _ _ ↦ Finset.sum_comm

/-- The same deficit bound holds for every rounded product in the ternary alphabet. -/
theorem ternary_product_alphabet_inequality (Z : Matrix n n ℝ)
    (hZ : ProductAlphabet (k := n) Z) :
    (3 / 4 : ℝ) * (Fintype.card n : ℝ) * (∑ i, ((Fintype.card n : ℝ) - Z i i)) ≤
      matrixLoss (allMaximum n) Z := by
  obtain ⟨U, V, hU, hV, rfl⟩ := hZ
  let k : ℝ := Fintype.card n
  let D (l i j : n) := 1 - U i l * V l j
  have hD (l i j : n) : 0 ≤ D l i j := by
    dsimp [D]
    rcases hU i l with hu | hu | hu <;> rcases hV l j with hv | hv | hv <;>
      rw [hu, hv] <;> norm_num
  have hproduct (i j : n) : k - (U * V) i j = ∑ l, D l i j := by
    simp only [D, k, Matrix.mul_apply, Finset.sum_sub_distrib, Finset.sum_const, Finset.card_univ,
      nsmul_eq_mul, mul_one]
  simp only [matrixLoss, allMaximum, Matrix.of_apply]
  change (3 / 4 : ℝ) * k * (∑ i, (k - (U * V) i i)) ≤ ∑ i, ∑ j, (k - (U * V) i j) ^ 2
  simp only [hproduct]
  calc
    _ = ∑ l, (3 / 4 : ℝ) * k * (∑ i, D l i i) := by rw [Finset.sum_comm, Finset.mul_sum]
    _ ≤ ∑ l, ∑ i, ∑ j, (D l i j) ^ 2 := Finset.sum_le_sum fun l _ ↦
      ternary_rankOne_alphabet_inequality (fun i ↦ U i l) (fun j ↦ V l j)
        (fun i ↦ hU i l) (fun j ↦ hV l j)
    _ = ∑ i, ∑ j, ∑ l, (D l i j) ^ 2 := reorder_three_sums _
    _ ≤ _ := Finset.sum_le_sum fun i _ ↦ Finset.sum_le_sum fun j _ ↦
      Finset.sum_sq_le_sq_sum_of_nonneg (fun l _ ↦ hD l i j)

end FixedGridQuantization

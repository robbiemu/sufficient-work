module

public import FixedGridQuantization.AlphabetInequality
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity

/-! Quantitative separation from the all-maximum code within the product alphabet. -/

@[expose] public section

open scoped BigOperators

namespace FixedGridQuantization

open AlphabetInequality

variable {n : Type*} [Fintype n]

def ternaryDeficit (u v : n → ℝ) (i j : n) : ℝ := 1 - u i * v j

omit [Fintype n] in
theorem ternaryDeficit_values (u v : n → ℝ) (hu : TernaryVector u) (hv : TernaryVector v)
    (i j : n) :
    ternaryDeficit u v i j = 0 ∨ ternaryDeficit u v i j = 1 ∨ ternaryDeficit u v i j = 2 := by
  rcases hu i with hu | hu | hu <;> rcases hv j with hv | hv | hv <;>
    simp [ternaryDeficit, hu, hv] <;> norm_num

omit [Fintype n] in
theorem ternaryDeficit_nonneg (u v : n → ℝ) (hu : TernaryVector u) (hv : TernaryVector v)
    (i j : n) : 0 ≤ ternaryDeficit u v i j := by
  rcases ternaryDeficit_values u v hu hv i j with h | h | h <;> norm_num [h]

/-- A nonzero rank-one channel deficit contributes at least n to the squared loss. -/
theorem rankOne_deficit_count (u v : n → ℝ) (hu : TernaryVector u) (hv : TernaryVector v)
    (i₀ j₀ : n) (hne : ternaryDeficit u v i₀ j₀ ≠ 0) :
    (Fintype.card n : ℝ) ≤ ∑ i, ∑ j, ternaryDeficit u v i j ^ 2 := by
  classical
  let D := ternaryDeficit u v
  have hsq (i j : n) (h : D i j ≠ 0) : 1 ≤ D i j ^ 2 := by
    rcases ternaryDeficit_values u v hu hv i j with he | he | he
    · exact False.elim (h he)
    · change D i j = 1 at he
      norm_num [he]
    · change D i j = 2 at he
      norm_num [he]
  by_cases hvar : ∃ j j' : n, v j ≠ v j'
  · obtain ⟨j, j', hd⟩ := hvar
    have hrow (i : n) : 1 ≤ ∑ l, D i l ^ 2 := by
      have hex : D i j ≠ 0 ∨ D i j' ≠ 0 := by
        by_contra! hn
        obtain ⟨h₁, h₂⟩ := hn
        have huj : u i * v j = 1 := by dsimp [D, ternaryDeficit] at h₁; linarith
        have huj' : u i * v j' = 1 := by dsimp [D, ternaryDeficit] at h₂; linarith
        have hu0 : u i ≠ 0 := by intro hz; simp [hz] at huj
        exact hd (mul_left_cancel₀ hu0 (huj.trans huj'.symm))
      rcases hex with hi | hi
      · exact (hsq i j hi).trans (Finset.single_le_sum (f := fun l ↦ D i l ^ 2)
          (fun l _ ↦ sq_nonneg _) (Finset.mem_univ j))
      · exact (hsq i j' hi).trans (Finset.single_le_sum (f := fun l ↦ D i l ^ 2)
          (fun l _ ↦ sq_nonneg _) (Finset.mem_univ j'))
    simpa using Finset.sum_le_sum (s := Finset.univ) (fun i _ ↦ hrow i)
  · push Not at hvar
    have hrow (j : n) : 1 ≤ D i₀ j ^ 2 := by
      have he : D i₀ j = D i₀ j₀ := by simp only [D, ternaryDeficit, hvar j j₀]
      rw [he]
      exact hsq i₀ j₀ hne
    exact (show (Fintype.card n : ℝ) ≤ ∑ j, D i₀ j ^ 2 by
      simpa using Finset.sum_le_sum (s := Finset.univ) (fun j _ ↦ hrow j)).trans
      (Finset.single_le_sum (f := fun i ↦ ∑ j, D i j ^ 2)
        (fun i _ ↦ Finset.sum_nonneg (fun _ _ ↦ sq_nonneg _)) (Finset.mem_univ i₀))

theorem productDeficit_eq_sum (U V : Matrix n n ℝ) (i j : n) :
    (Fintype.card n : ℝ) - (U * V) i j =
      ∑ l, ternaryDeficit (U · l) (V l ·) i j := by
  simp [Matrix.mul_apply, ternaryDeficit, Finset.sum_sub_distrib]

theorem productDeficit_le_sq (U V : Matrix n n ℝ) (hU : TernaryMatrix U) (hV : TernaryMatrix V)
    (i j : n) :
    (Fintype.card n : ℝ) - (U * V) i j ≤ ((Fintype.card n : ℝ) - (U * V) i j) ^ 2 := by
  rw [productDeficit_eq_sum]
  let d (l : n) := ternaryDeficit (U · l) (V l ·) i j
  change (∑ l, d l) ≤ (∑ l, d l) ^ 2
  have h (l : n) : d l ≤ d l ^ 2 := by
    have hV := ternaryDeficit_values (U · l) (V l ·) (fun k ↦ hU k l) (hV l) i j
    change d l = 0 ∨ d l = 1 ∨ d l = 2 at hV
    rcases hV with h | h | h <;> norm_num [h]
  exact (Finset.sum_le_sum (fun l _ ↦ h l)).trans
    (Finset.sum_sq_le_sq_sum_of_nonneg fun l _ ↦ ternaryDeficit_nonneg _ _ (fun k ↦ hU k l) (hV l) i j)

theorem productDeficit_count (U V : Matrix n n ℝ) (hU : TernaryMatrix U) (hV : TernaryMatrix V)
    (hne : U * V ≠ allMaximum n) : (Fintype.card n : ℝ) ≤ matrixLoss (allMaximum n) (U * V) := by
  classical
  let d (l i j : n) := ternaryDeficit (U · l) (V l ·) i j
  have hnonneg (l i j : n) : 0 ≤ d l i j :=
    ternaryDeficit_nonneg _ _ (fun k ↦ hU k l) (hV l) i j
  have hex : ∃ l i j, d l i j ≠ 0 := by
    by_contra! h
    apply hne
    ext i j
    have hsum : (∑ l, d l i j) = 0 := Finset.sum_eq_zero fun l _ ↦ h l i j
    have hd := productDeficit_eq_sum U V i j
    change _ = (∑ l, d l i j) at hd
    rw [hsum] at hd
    exact (sub_eq_zero.mp hd).symm
  obtain ⟨l, i, j, hl⟩ := hex
  refine (rankOne_deficit_count _ _ (fun k ↦ hU k l) (hV l) i j hl).trans ?_
  simp only [matrixLoss, allMaximum, Matrix.of_apply, productDeficit_eq_sum]
  refine Finset.sum_le_sum fun i _ ↦ Finset.sum_le_sum fun j _ ↦ ?_
  exact pow_le_pow_left₀ (hnonneg l i j)
    (Finset.single_le_sum (fun k _ ↦ hnonneg k i j) (Finset.mem_univ l)) 2

theorem allMaximum_inAlphabet : ProductAlphabet (k := n) (allMaximum n) := by
  let J : Matrix n n ℝ := Matrix.of fun _ _ ↦ 1
  refine ⟨J, J, fun _ _ ↦ Or.inr (Or.inr rfl), fun _ _ ↦ Or.inr (Or.inr rfl), ?_⟩
  ext i j
  simp [J, Matrix.mul_apply, allMaximum]

end FixedGridQuantization

module

public import FixedGridQuantization.Depressed.LocalLoss
import Mathlib.Data.Fintype.Lattice
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

@[expose] public section

open scoped BigOperators Matrix

namespace FixedGridQuantization.Depressed

variable {n : Type*} [Fintype n] [DecidableEq n] [Nonempty n]

open AlphabetInequality

omit [Nonempty n] in
private theorem two_le_sum (f : n → ℝ) (hf : ∀ i, 0 ≤ f i) {i j : n} (hij : i ≠ j) :
    f i + f j ≤ ∑ l, f l := by
  simpa [hij] using Finset.sum_le_sum_of_subset_of_nonneg (Finset.subset_univ ({i,j} : Finset n))
    (f := f) (fun l _ _ ↦ hf l)

omit [Nonempty n] in
private theorem zero_pair (u v : n → ℝ) {i j : n} (hne : i ≠ j)
    (hi : u i=0) (hj : u j=0 ∨ v j=0) :
    2*(Fintype.card n : ℝ)-1 ≤ ∑ a, ∑ b, ternaryDeficit u v a b ^2 := by
  let k : ℝ := Fintype.card n
  let row (a : n) := ∑ b, ternaryDeficit u v a b ^2
  have hrow0 (a : n) (h : u a=0) : row a = k := by simp [row,ternaryDeficit,h,k]
  have hnn (a : n) : 0 ≤ row a := Finset.sum_nonneg (fun _ _ ↦ sq_nonneg _)
  rcases hj with hj | hj
  · have hsum := two_le_sum row hnn hne
    rw [hrow0 i hi,hrow0 j hj] at hsum
    change 2*k-1 ≤ ∑ a, row a
    linarith
  · have hrow (a : n) : 1 ≤ row a := by
      have hsingle := Finset.single_le_sum (f := fun b ↦ ternaryDeficit u v a b^2)
        (fun _ _ ↦ sq_nonneg _) (Finset.mem_univ j)
      simpa [ternaryDeficit,hj,row] using hsingle
    have hsum := Finset.sum_le_sum (s := Finset.univ) (f := fun a ↦
      (1 : ℝ) + (if a=i then k-1 else 0)) (g := row) (fun a _ ↦ by
        by_cases ha : a=i
        · subst a; simp [hrow0 i hi]
        · simpa [ha] using hrow a)
    simp only [Finset.sum_add_distrib, Finset.sum_const, Finset.card_univ, nsmul_eq_mul, mul_one,
      Finset.sum_ite_eq', Finset.mem_univ, ite_true] at hsum
    change k+(k-1) ≤ _ at hsum
    change 2*k-1 ≤ ∑ a, row a
    linarith

omit [Nonempty n] in
private theorem two_diagonal_ones (u v : n → ℝ) {i j : n} (hne : i ≠ j)
    (hi : ternaryDeficit u v i i=1) (hj : ternaryDeficit u v j j=1) :
    2*(Fintype.card n : ℝ)-1 ≤ ∑ a, ∑ b, ternaryDeficit u v a b ^2 := by
  have hz (a : n) (ha : ternaryDeficit u v a a=1) : u a=0 ∨ v a=0 := by
    apply mul_eq_zero.mp
    dsimp [ternaryDeficit] at ha
    linarith
  rcases hz i hi with h | h
  · exact zero_pair u v hne h (hz j hj)
  · have hbound := zero_pair v u hne h (hz j hj).symm
    rw [Finset.sum_comm] at hbound
    simpa only [ternaryDeficit,mul_comm] using hbound

omit [Nonempty n] in
private theorem negative_diagonal (u v : n → ℝ) (hu : TernaryVector u) (hv : TernaryVector v)
    {i : n} (hi : ternaryDeficit u v i i=2) (htr : ∑ j, ternaryDeficit u v j j = 2) :
    2*(Fintype.card n : ℝ)-1 ≤ ∑ a, ∑ b, ternaryDeficit u v a b ^2 := by
  let D := ternaryDeficit u v
  let E := ∑ a, ∑ b, D a b^2
  have hcross (j : n) : 4 ≤ D i j^2 + D j i^2 := by
    by_cases hj : i=j
    · subst j
      change 4 ≤ ternaryDeficit u v i i ^2 + ternaryDeficit u v i i ^2
      norm_num [hi]
    · have hpair := two_le_sum (fun a ↦ D a a) (fun a ↦ ternaryDeficit_nonneg u v hu hv a a) hj
      change ternaryDeficit u v i i + ternaryDeficit u v j j ≤ ∑ a, ternaryDeficit u v a a at hpair
      rw [hi,htr] at hpair
      have hdj : D j j=0 := by
        apply le_antisymm _ (ternaryDeficit_nonneg u v hu hv j j)
        linarith only [hpair]
      dsimp [D,ternaryDeficit] at hi hdj ⊢
      rcases hu i with h₁ | h₁ | h₁ <;> rcases hv i with h₂ | h₂ | h₂ <;> norm_num [h₁,h₂] at hi
      all_goals rcases hu j with h₃ | h₃ | h₃ <;> rcases hv j with h₄ | h₄ | h₄ <;> norm_num [h₃,h₄] at hdj
      all_goals norm_num [h₁,h₂,h₃,h₄]
  have hsum := Finset.sum_le_sum (s := Finset.univ) (fun j _ ↦ hcross j)
  have hrow : ∑ j, D i j^2 ≤ E := Finset.single_le_sum (fun j _ ↦
    Finset.sum_nonneg (fun l (_ : l ∈ (Finset.univ : Finset n)) ↦ sq_nonneg (D j l))) (Finset.mem_univ i)
  have hcol : ∑ j, D j i^2 ≤ E := Finset.sum_le_sum fun j _ ↦
    Finset.single_le_sum (fun l _ ↦ sq_nonneg (D j l)) (Finset.mem_univ i)
  simp only [Finset.sum_add_distrib, Finset.sum_const, Finset.card_univ,nsmul_eq_mul] at hsum
  change 2*(Fintype.card n : ℝ)-1 ≤ E
  linarith

omit [Nonempty n] in
/-- If the diagonal trace is two, two zero coefficients force two whole rows
or columns of deficits (with at most one overlap). A sign mismatch at a
single diagonal position instead forces four units of cross-pair cost. -/
theorem trace_two_count (u v : n → ℝ) (hu : TernaryVector u) (hv : TernaryVector v)
    (htr : ∑ j, ternaryDeficit u v j j = 2) :
    2*(Fintype.card n : ℝ)-1 ≤ ∑ a, ∑ b, ternaryDeficit u v a b ^2 := by
  let D := ternaryDeficit u v
  by_cases hex : ∃ i, D i i=2
  · obtain ⟨i,hi⟩ := hex
    exact negative_diagonal u v hu hv hi htr
  have hbits (i) : D i i=0 ∨ D i i=1 := by
    rcases ternaryDeficit_values u v hu hv i i with h | h | h
    · exact Or.inl h
    · exact Or.inr h
    · exact False.elim (hex ⟨i,h⟩)
  have hex₁ : ∃ i, D i i=1 := by
    by_contra! hh
    have hz (i : n) := (hbits i).resolve_right (hh i)
    change ∑ i, D i i=2 at htr
    simp [hz] at htr
  obtain ⟨i,hi⟩ := hex₁
  have hex₂ : ∃ j, i ≠ j ∧ D j j=1 := by
    by_contra! hh
    have he (j : n) : D j j = if j=i then 1 else 0 := by
      by_cases hj : j=i
      · simpa [hj] using hi
      · simpa [hj] using (hbits j).resolve_right (hh j (Ne.symm hj))
    change ∑ i, D i i=2 at htr
    simp [he] at htr
  obtain ⟨j,hne,hj⟩ := hex₂
  exact two_diagonal_ones u v hne hi hj

end FixedGridQuantization.Depressed

module

public import FixedGridQuantization.Depressed.RunnerPenalty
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

omit [DecidableEq n] [Nonempty n] in
private theorem sum_channels (D : n → n → n → ℝ) :
    (∑ i, ∑ j, ∑ l, D l i j) = ∑ l, ∑ i, ∑ j, D l i j := by
  rw [Finset.sum_comm (f := fun l i ↦ ∑ j, D l i j)]
  exact Finset.sum_congr rfl fun i _ ↦ Finset.sum_comm

/-- Multiple changed channels pay the sum of their individual penalties.
At equality exactly one survives, with a full row or column of unit deficits. -/
theorem localTarget_runner_comparison (hsize : 3 ≤ Fintype.card n) (Z : Matrix n n ℝ)
    (hZ : ProductAlphabet (k := n) Z) (hne : Z ≠ allMaximum n) :
    let k : ℝ := Fintype.card n
    let δ := k/4+1/6
    let ε := 1/(100*k^2)
    let cost := matrixLoss localTarget (allMaximum n) + k - 2*δ - 2*k*ε
    cost ≤ matrixLoss localTarget Z ∧
      (matrixLoss localTarget Z ≤ cost → ∃ p : n, Z = columnDrop p ∨ Z = (columnDrop p)ᵀ) := by
  obtain ⟨U,V,hU,hV,rfl⟩ := hZ
  let k : ℝ := Fintype.card n
  let δ := k/4+1/6
  let ε := 1/(100*k^2)
  let r := (1-2*ε)*k-2*δ
  let D (l : n) := ternaryDeficit (U · l) (V l ·)
  have hk : 3 ≤ k := by dsimp [k]; exact_mod_cast hsize
  have hr : 0 < r := (local_penalty_parameters hk).2.2.2.1
  have hE (i j : n) : k - (U*V) i j = ∑ l, D l i j := productDeficit_eq_sum U V i j
  have hpos (l i j : n) : 0 ≤ D l i j :=
    ternaryDeficit_nonneg _ _ (fun i ↦ hU i l) (hV l) i j
  have hone (l i j : n) (h : D l i j ≠ 0) : r ≤ deficitPenalty (D l) δ ε :=
    (rankOne_penalty (fun i ↦ hU i l) (hV l) hsize i j h).1
  have hpen (l : n) : 0 ≤ deficitPenalty (D l) δ ε := by
    by_cases hex : ∃ i j, D l i j ≠ 0
    · obtain ⟨i,j,h⟩ := hex
      exact hr.le.trans (hone l i j h)
    · push Not at hex
      simp [deficitPenalty,hex]
  have hex : ∃ l i j, D l i j ≠ 0 := by
    by_contra! h
    apply hne
    ext i j
    have he := hE i j
    simp only [h, Finset.sum_const_zero] at he
    exact (sub_eq_zero.mp he).symm
  obtain ⟨l,i,j,h⟩ := hex
  let f (a : n) := deficitPenalty (D a) δ ε
  have selected : r ≤ f l := hone l i j h
  have single : f l ≤ ∑ a, f a := Finset.single_le_sum (fun a _ ↦ hpen a) (Finset.mem_univ l)
  have hsq : (∑ l, ∑ i, ∑ j, D l i j^2) ≤ ∑ i, ∑ j, (∑ l, D l i j)^2 := by
    rw [← sum_channels (fun l i j ↦ D l i j^2)]
    exact Finset.sum_le_sum fun i _ ↦ Finset.sum_le_sum fun j _ ↦
      Finset.sum_sq_le_sq_sum_of_nonneg (fun l _ ↦ hpos l i j)
  have he := loss_expansion localTarget (U*V) (δ := δ) (ε := ε) rfl
  change _ = (∑ i, ∑ j, (k-(U*V) i j)^2) - 2*δ*(∑ i, (k-(U*V) i i)) -
    2*ε*(∑ i, ∑ j, (k-(U*V) i j)) at he
  simp only [hE,sum_channels D] at he
  rw [Finset.sum_comm (f := fun i l ↦ D l i i)] at he
  have total : ∑ a, f a ≤ matrixLoss localTarget (U*V) - matrixLoss localTarget (allMaximum n) := by
    simp only [f, deficitPenalty, Finset.sum_sub_distrib, ← Finset.mul_sum]
    linarith only [he, hsq]
  dsimp only
  constructor
  · have hbound := (selected.trans single).trans total
    change matrixLoss localTarget (allMaximum n) + k - 2*δ - 2*k*ε ≤ _
    dsimp only [r] at hbound
    linarith only [hbound]
  · intro ht
    change matrixLoss localTarget (U*V) ≤ matrixLoss localTarget (allMaximum n) + k - 2*δ - 2*k*ε at ht
    have cap : ∑ a, f a ≤ r := by
      dsimp only [r]
      linarith only [ht, total]
    have hzero (a : n) (ha : a ≠ l) (x y : n) : D a x y = 0 := by
      by_contra hn
      have pair : f a + f l ≤ ∑ b, f b := by
        simpa [ha] using Finset.sum_le_sum_of_subset_of_nonneg (Finset.subset_univ ({a,l} : Finset n))
          (f := f) (fun b _ _ ↦ hpen b)
      have active : r ≤ f a := hone a x y hn
      linarith only [pair, selected, active, cap, hr]
    have hsingle (x y : n) : k - (U*V) x y = D l x y := by
      rw [hE]
      exact Finset.sum_eq_single_of_mem l (Finset.mem_univ l) (fun a _ ha ↦ hzero a ha x y)
    obtain ⟨hEnergy, hTrace⟩ :=
      (rankOne_penalty (fun i ↦ hU i l) (hV l) hsize i j h).2 (single.trans cap)
    obtain ⟨p, hcol | hrow⟩ :=
      rankOne_runner_shape _ _ (fun i ↦ hU i l) (hV l) hEnergy hTrace
    · refine ⟨p, Or.inl ?_⟩
      ext x y
      change _ = k - (if y = p then 1 else 0)
      linarith only [(hsingle x y).trans (hcol x y)]
    · refine ⟨p, Or.inr ?_⟩
      ext x y
      change _ = k - (if x = p then 1 else 0)
      linarith only [(hsingle x y).trans (hrow x y)]

end FixedGridQuantization.Depressed

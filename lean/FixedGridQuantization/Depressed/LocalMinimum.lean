module

public import FixedGridQuantization.Depressed.TraceTwo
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

private noncomputable def penalty (D : n → n → ℝ) (δ ε : ℝ) : ℝ :=
  (∑ i, ∑ j, D i j^2) - 2*δ*(∑ i, D i i) - 2*ε*(∑ i, ∑ j, D i j)

private theorem parameter_bounds {k : ℝ} (hk : 3 ≤ k) :
    let δ := k/4+1/6
    let ε := 1/(100*k^2)
    let c := 1-2*ε
    0 < δ ∧ 0 ≤ ε ∧ 0 < c ∧ 0 < c*k-2*δ ∧
      2*δ ≤ c*(k-1) ∧ 4*δ ≤ (5/4)*c*k ∧ 0 ≤ (3/4)*c*k-2*δ := by
  obtain ⟨z,hz,rfl⟩ := exists_nonneg_add_of_le hk
  dsimp only
  repeat' apply And.intro
  all_goals try positivity
  all_goals field_simp
  all_goals first | apply sub_pos.mp | apply sub_nonneg.mp
  all_goals ring_nf
  all_goals positivity

private theorem rankOne_penalty {u v : n → ℝ} (hu : TernaryVector u) (hv : TernaryVector v)
    (hsize : 3 ≤ Fintype.card n) (i₀ j₀ : n) (hne : ternaryDeficit u v i₀ j₀ ≠ 0) :
    let k : ℝ := Fintype.card n
    let δ := k/4+1/6
    let ε := 1/(100*k^2)
    (1-2*ε)*k-2*δ ≤ penalty (ternaryDeficit u v) δ ε := by
  let k : ℝ := Fintype.card n
  let δ := k/4+1/6
  let ε := 1/(100*k^2)
  let c := 1-2*ε
  let D := ternaryDeficit u v
  let E := ∑ i, ∑ j, D i j^2
  let T := ∑ i, D i i
  let S := ∑ i, ∑ j, D i j
  change c*k-2*δ ≤ E-2*δ*T-2*ε*S
  have hk : 3 ≤ k := by dsimp [k]; exact_mod_cast hsize
  obtain ⟨hδ,hε,hc,_,h₂,h₃,hcoef⟩ := parameter_bounds hk
  change 0 < c at hc
  change 0 < δ at hδ
  change 0 ≤ ε at hε
  change 2*δ ≤ c*(k-1) at h₂
  change 4*δ ≤ (5/4)*c*k at h₃
  change 0 ≤ (3/4)*c*k-2*δ at hcoef
  have hmass : S ≤ E := by
    apply Finset.sum_le_sum
    intro i _
    refine Finset.sum_le_sum fun j _ ↦ ?_
    change ternaryDeficit u v i j ≤ ternaryDeficit u v i j ^2
    rcases ternaryDeficit_values _ _ hu hv i j with h | h | h <;> norm_num [h]
  have herr : c*E-2*δ*T ≤ E-2*δ*T-2*ε*S := by
    dsimp [c]
    linarith only [mul_le_mul_of_nonneg_left hmass (show 0 ≤ 2*ε by linarith)]
  apply le_trans _ herr
  by_cases hlow : T ≤ 1
  · have hE : k ≤ E := rankOne_deficit_count _ _ hu hv i₀ j₀ hne
    linarith only [mul_le_mul_of_nonneg_left hE hc.le, mul_le_mul_of_nonneg_left hlow hδ.le]
  by_cases hhigh : 3 ≤ T
  · have hE : (3/4)*k*T ≤ E := ternary_rankOne_alphabet_inequality _ _ hu hv
    have hT := mul_le_mul_of_nonneg_left hhigh hcoef
    linarith only [hT,mul_le_mul_of_nonneg_left hE hc.le,h₃]
  · have hint (i : n) : ∃ z : ℕ, D i i=z := by
      rcases ternaryDeficit_values _ _ hu hv i i with h | h | h
      · exact ⟨0,by simpa using h⟩
      · exact ⟨1,by simpa using h⟩
      · exact ⟨2,by simpa using h⟩
    choose z hz using hint
    have htn : T = (∑ i, z i : ℕ) := by simp [T,hz]
    have ht2 : T=2 := by
      rw [htn] at hlow hhigh ⊢
      push Not at hlow hhigh
      have h₁ : 1 < ∑ i, z i := by exact_mod_cast hlow
      have h₂' : (∑ i, z i) < 3 := by exact_mod_cast hhigh
      exact_mod_cast (show (∑ i, z i)=2 by omega)
    have hE : 2*k-1 ≤ E := trace_two_count _ _ hu hv ht2
    rw [ht2]
    linarith only [mul_le_mul_of_nonneg_left hE hc.le,h₂]

omit [DecidableEq n] [Nonempty n] in
private theorem sum_channels (D : n → n → n → ℝ) :
    (∑ i, ∑ j, ∑ l, D l i j) = ∑ l, ∑ i, ∑ j, D l i j := by
  rw [Finset.sum_comm (f := fun l i ↦ ∑ j, D l i j)]
  exact Finset.sum_congr rfl fun i _ ↦ Finset.sum_comm

/-- Every other product in the complete alphabet costs at least the price
of lowering one column. Multiple changed channels have nonnegative cross terms. -/
theorem localTarget_runner_lower (hsize : 3 ≤ Fintype.card n) (Z : Matrix n n ℝ)
    (hZ : ProductAlphabet (k := n) Z) (hne : Z ≠ allMaximum n) :
    let k : ℝ := Fintype.card n
    let δ := k/4+1/6
    let ε := 1/(100*k^2)
    matrixLoss localTarget (allMaximum n) + k - 2*δ-2*k*ε ≤ matrixLoss localTarget Z := by
  obtain ⟨U,V,hU,hV,rfl⟩ := hZ
  let k : ℝ := Fintype.card n
  let δ := k/4+1/6
  let ε := 1/(100*k^2)
  let r := (1-2*ε)*k-2*δ
  let D (l : n) := ternaryDeficit (U · l) (V l ·)
  have hk : 3 ≤ k := by dsimp [k]; exact_mod_cast hsize
  have hr : 0 < r := (parameter_bounds hk).2.2.2.1
  have hE (i j : n) : k - (U*V) i j = ∑ l, D l i j := productDeficit_eq_sum U V i j
  have hpos (l i j : n) : 0 ≤ D l i j :=
    ternaryDeficit_nonneg _ _ (fun i ↦ hU i l) (hV l) i j
  have hone (l i j : n) (h : D l i j ≠ 0) : r ≤ penalty (D l) δ ε :=
    rankOne_penalty (fun i ↦ hU i l) (hV l) hsize i j h
  have hpen (l : n) : 0 ≤ penalty (D l) δ ε := by
    by_cases hex : ∃ i j, D l i j ≠ 0
    · obtain ⟨i,j,h⟩ := hex
      exact hr.le.trans (hone l i j h)
    · push Not at hex
      simp [penalty,hex]
  have hex : ∃ l i j, D l i j ≠ 0 := by
    by_contra! h
    apply hne
    ext i j
    have he := hE i j
    simp only [h, Finset.sum_const_zero] at he
    exact (sub_eq_zero.mp he).symm
  obtain ⟨l,i,j,h⟩ := hex
  have hsum := (hone l i j h).trans (Finset.single_le_sum (fun x _ ↦ hpen x) (Finset.mem_univ l))
  have hsq : (∑ l, ∑ i, ∑ j, D l i j^2) ≤ ∑ i, ∑ j, (∑ l, D l i j)^2 := by
    rw [← sum_channels (fun l i j ↦ D l i j^2)]
    exact Finset.sum_le_sum fun i _ ↦ Finset.sum_le_sum fun j _ ↦
      Finset.sum_sq_le_sq_sum_of_nonneg (fun l _ ↦ hpos l i j)
  have he := loss_expansion localTarget (U*V) (δ := δ) (ε := ε) rfl
  change _ = (∑ i, ∑ j, (k-(U*V) i j)^2) - 2*δ*(∑ i, (k-(U*V) i i)) -
    2*ε*(∑ i, ∑ j, (k-(U*V) i j)) at he
  simp only [hE,sum_channels D] at he
  rw [Finset.sum_comm (f := fun i l ↦ D l i i)] at he
  simp only [penalty,Finset.sum_sub_distrib, ←Finset.mul_sum] at hsum
  change matrixLoss localTarget (allMaximum n)+k-2*δ-2*k*ε ≤ _
  dsimp only [r] at hsum
  linarith only [he,hsum,hsq]

/-- The exact optimized ternary loss at the specified Kε in every n≥3.
The least value is attained by an exact factorization in strict cells. -/
theorem localTarget_attainable_isLeast (hsize : 3 ≤ Fintype.card n) :
    let k : ℝ := Fintype.card n
    let δ := k/4+1/6
    let ε := 1/(100*k^2)
    IsLeast {z : ℝ | ∃ Z : Matrix n n ℝ, Attainable localTarget Z ∧ matrixLoss localTarget Z=z}
      (k*δ^2+2*k*δ*ε+k^2*ε^2 + k -2*δ-2*k*ε) := by
  dsimp only
  rw [← localTarget_maximum_loss (n := n)]
  let p : n := Classical.choice inferInstance
  refine ⟨⟨columnDrop p,localTarget_columnDrop hsize p,localTarget_columnDrop_loss p⟩,?_⟩
  rintro _ ⟨Z,hZ,rfl⟩
  exact localTarget_runner_lower hsize Z (attainable_mem_alphabet hZ)
    (fun he ↦ localTarget_unreachable hsize (he ▸ hZ))

end FixedGridQuantization.Depressed

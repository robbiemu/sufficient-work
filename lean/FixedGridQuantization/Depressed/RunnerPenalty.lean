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

noncomputable def deficitPenalty (D : n → n → ℝ) (δ ε : ℝ) : ℝ :=
  (∑ i, ∑ j, D i j^2) - 2*δ*(∑ i, D i i) - 2*ε*(∑ i, ∑ j, D i j)

theorem local_penalty_parameters {k : ℝ} (hk : 3 ≤ k) :
    let δ := k/4+1/6
    let ε := 1/(100*k^2)
    let c := 1-2*ε
    0 < δ ∧ 0 ≤ ε ∧ 0 < c ∧ 0 < c*k-2*δ ∧
      2*δ < c*(k-1) ∧ 4*δ < (5/4)*c*k ∧ 0 ≤ (3/4)*c*k-2*δ := by
  obtain ⟨z,hz,rfl⟩ := exists_nonneg_add_of_le hk
  dsimp only
  repeat' apply And.intro
  all_goals try positivity
  all_goals field_simp
  all_goals first | apply sub_pos.mp | apply sub_nonneg.mp
  all_goals ring_nf
  all_goals positivity

/-- A nonzero channel pays at least the one-drop penalty. Equality forces one
unit of trace and exactly n units of squared deficit. -/
theorem rankOne_penalty {u v : n → ℝ} (hu : TernaryVector u) (hv : TernaryVector v)
    (hsize : 3 ≤ Fintype.card n) (i₀ j₀ : n) (hne : ternaryDeficit u v i₀ j₀ ≠ 0) :
    let k : ℝ := Fintype.card n
    let δ := k/4+1/6
    let ε := 1/(100*k^2)
    let D := ternaryDeficit u v
    let r := (1-2*ε)*k-2*δ
    r ≤ deficitPenalty D δ ε ∧ (deficitPenalty D δ ε ≤ r →
      (∑ i, ∑ j, D i j ^ 2) = k ∧ (∑ i, D i i) = 1) := by
  let k : ℝ := Fintype.card n
  let δ := k/4+1/6
  let ε := 1/(100*k^2)
  let c := 1-2*ε
  let D := ternaryDeficit u v
  let E := ∑ i, ∑ j, D i j^2
  let T := ∑ i, D i i
  let S := ∑ i, ∑ j, D i j
  let r := c*k-2*δ
  change r ≤ deficitPenalty D δ ε ∧ (deficitPenalty D δ ε ≤ r → E = k ∧ T = 1)
  have hk : 3 ≤ k := by dsimp [k]; exact_mod_cast hsize
  obtain ⟨hδ,hε,hc,_,h₂,h₃,hcoef⟩ := local_penalty_parameters hk
  change 0 < c at hc
  change 0 < δ at hδ
  change 0 ≤ ε at hε
  change 2*δ < c*(k-1) at h₂
  change 4*δ < (5/4)*c*k at h₃
  change 0 ≤ (3/4)*c*k-2*δ at hcoef
  have hmass : S ≤ E := by
    apply Finset.sum_le_sum
    intro i _
    refine Finset.sum_le_sum fun j _ ↦ ?_
    change ternaryDeficit u v i j ≤ ternaryDeficit u v i j ^2
    rcases ternaryDeficit_values _ _ hu hv i j with h | h | h <;> norm_num [h]
  have herr : c*E-2*δ*T ≤ deficitPenalty D δ ε := by
    change (1-2*ε)*E-2*δ*T ≤ E-2*δ*T-2*ε*S
    linarith only [mul_le_mul_of_nonneg_left hmass (show 0 ≤ 2*ε by linarith)]
  by_cases hlow : T ≤ 1
  · have hE : k ≤ E := rankOne_deficit_count _ _ hu hv i₀ j₀ hne
    have hE' := mul_le_mul_of_nonneg_left hE hc.le
    have hT' := mul_le_mul_of_nonneg_left hlow hδ.le
    refine ⟨?_, fun h ↦ ⟨?_, ?_⟩⟩
    · dsimp only [r]
      linarith only [herr, hE', hT']
    · apply le_antisymm _ hE
      by_contra! hge
      dsimp only [r] at h
      linarith only [herr, h, mul_lt_mul_of_pos_left hge hc, hT']
    · apply le_antisymm hlow
      by_contra! hlt
      dsimp only [r] at h
      linarith only [herr, h, hE', mul_lt_mul_of_pos_left hlt hδ]
  by_cases hhigh : 3 ≤ T
  · have hE : (3/4)*k*T ≤ E := ternary_rankOne_alphabet_inequality _ _ hu hv
    have hT := mul_le_mul_of_nonneg_left hhigh hcoef
    have hgt : r < deficitPenalty D δ ε := by
      dsimp only [r]
      linarith only [herr, hT, mul_le_mul_of_nonneg_left hE hc.le, h₃]
    exact ⟨hgt.le, fun h ↦ False.elim (hgt.not_ge h)⟩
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
    have hgt : r < deficitPenalty D δ ε := by
      dsimp only [r]
      rw [ht2] at herr
      linarith only [herr, mul_le_mul_of_nonneg_left hE hc.le, h₂]
    exact ⟨hgt.le, fun h ↦ False.elim (hgt.not_ge h)⟩

omit [Nonempty n] in
/-- A whole row of unit deficits already contributes n to the squared norm. -/
private theorem unit_row_of_energy (D : n → n → ℝ) (p : n)
    (hp : ∀ j, D p j = 1) (hE : (∑ i, ∑ j, D i j ^ 2) = Fintype.card n) :
    ∀ i j, D i j = if i = p then 1 else 0 := by
  let row (i : n) := ∑ j, D i j ^ 2
  let mask (i : n) : ℝ := if i = p then Fintype.card n else 0
  have lower (i : n) : mask i ≤ row i := by
    by_cases hi : i = p
    · simp [row, mask, hi, hp]
    · simpa only [mask, ite_eq_right hi] using Finset.sum_nonneg (fun j _ ↦ sq_nonneg (D i j))
  have heq : ∑ i, mask i = ∑ i, row i := by
    change (∑ i, mask i) = ∑ i, ∑ j, D i j ^ 2
    rw [hE]
    simp [mask]
  have hrows := (Finset.sum_eq_sum_iff_of_le (fun i _ ↦ lower i)).mp heq
  intro i j
  by_cases hi : i = p
  · simpa [hi] using hp j
  · have hz : (∑ j, D i j ^ 2) = 0 := by
      simpa only [mask, row, ite_eq_right hi] using (hrows i (Finset.mem_univ i)).symm
    have hsq := (Finset.sum_eq_zero_iff_of_nonneg (fun j _ ↦ sq_nonneg (D i j))).mp hz j
      (Finset.mem_univ j)
    simpa only [ite_eq_right hi] using (sq_eq_zero_iff.mp hsq)

omit [Nonempty n] in
/-- A unit trace supplies a zero left or right coefficient. Its row or column
exhausts the squared deficit at equality. -/
theorem rankOne_runner_shape (u v : n → ℝ) (hu : TernaryVector u) (hv : TernaryVector v)
    (hE : (∑ i, ∑ j, ternaryDeficit u v i j ^ 2) = Fintype.card n)
    (hT : (∑ i, ternaryDeficit u v i i) = 1) :
    ∃ p : n, (∀ i j, ternaryDeficit u v i j = if j = p then 1 else 0) ∨
      (∀ i j, ternaryDeficit u v i j = if i = p then 1 else 0) := by
  have hex : ∃ p, ternaryDeficit u v p p = 1 := by
    by_contra! hn
    have hz (i : n) : ternaryDeficit u v i i = 0 := by
      have hle := (Finset.single_le_sum (f := fun a ↦ ternaryDeficit u v a a)
        (fun a _ ↦ ternaryDeficit_nonneg u v hu hv a a) (Finset.mem_univ i)).trans_eq hT
      rcases ternaryDeficit_values u v hu hv i i with h | h | h
      · exact h
      · exact False.elim (hn i h)
      · linarith only [h, hle]
    simp [hz] at hT
  obtain ⟨p, hp⟩ := hex
  have huv : u p = 0 ∨ v p = 0 := by
    apply mul_eq_zero.mp
    dsimp [ternaryDeficit] at hp
    linarith only [hp]
  refine ⟨p, ?_⟩
  rcases huv with h | h
  · exact Or.inr (unit_row_of_energy _ p (fun j ↦ by simp [ternaryDeficit, h]) hE)
  · have hEt : (∑ j, ∑ i, ternaryDeficit u v i j ^ 2) = Fintype.card n := by
      rwa [Finset.sum_comm]
    have hcol := unit_row_of_energy (fun j i ↦ ternaryDeficit u v i j) p
      (fun i ↦ by simp [ternaryDeficit, h]) hEt
    exact Or.inl (fun i j ↦ hcol j i)

end FixedGridQuantization.Depressed

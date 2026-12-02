module

public import FixedGridQuantization.Coupled.AdjacentObstruction
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-! Exact losses and entrywise integer uniqueness for the adjacent-code obstruction. -/

@[expose] public section

namespace FixedGridQuantization.Coupled

def adjacentIntegers : Matrix (Fin 2) (Fin 2) ℤ := !![2, 1; 1, 1]

private theorem adjacent_cast (i j : Fin 2) : (adjacentIntegers i j : ℝ) = adjacentCode i j := by
  fin_cases i <;> fin_cases j <;> norm_num [adjacentIntegers, adjacentCode]

private theorem adjacent_distance {e : ℝ} (he : e ≤ 1/20) (i j : Fin 2) :
    |adjacentTarget e i j - (adjacentIntegers i j : ℝ)| = 1/2-e := by
  fin_cases i <;> fin_cases j <;> norm_num [adjacentTarget, adjacentIntegers] <;>
    (first | rw [abs_of_nonneg (by linarith)] | rw [abs_of_nonpos (by linarith)]) <;> linarith

private theorem integer_separation {k c : ℤ} (h : k ≠ c) : (1:ℝ) ≤ |(k:ℝ)-c| := by
  rcases lt_or_gt_of_ne h with hl | hl
  · have hle : k+1 ≤ c := by omega
    have hx : (k:ℝ)+1 ≤ c := by exact_mod_cast hle
    rw [abs_of_nonpos (by linarith)]
    linarith
  · have hle : c+1 ≤ k := by omega
    have hx : (c:ℝ)+1 ≤ k := by exact_mod_cast hle
    rw [abs_of_nonneg (by linarith)]
    linarith

/-- Any change in an integer coordinate costs at least 2e in squared distance. -/
theorem adjacent_integer_penalty {e : ℝ} (he : 0 < e) (he' : e ≤ 1/20)
    (i j : Fin 2) (k : ℤ) (hne : k ≠ adjacentIntegers i j) :
    (1/2-e)^2 + 2*e ≤ (adjacentTarget e i j-(k:ℝ))^2 := by
  have hsep := integer_separation hne
  have ht := abs_sub_le (k:ℝ) (adjacentTarget e i j) (adjacentIntegers i j : ℝ)
  rw [abs_sub_comm (k:ℝ) (adjacentTarget e i j), adjacent_distance he'] at ht
  have hmag : 1/2+e ≤ |adjacentTarget e i j-(k:ℝ)| := by linarith only [ht, hsep]
  have hsq := pow_le_pow_left₀ (by linarith : 0 ≤ 1/2+e) hmag 2
  rw [sq_abs] at hsq
  nlinarith only [hsq]

theorem adjacent_entrywise_unique {e : ℝ} (he : 0 < e) (he' : e ≤ 1/20)
    (i j : Fin 2) (k : ℤ) (hne : k ≠ adjacentIntegers i j) :
    (adjacentTarget e i j - adjacentCode i j)^2 < (adjacentTarget e i j - (k:ℝ))^2 := by
  rw [← adjacent_cast, ← sq_abs, adjacent_distance he']
  linarith only [he, adjacent_integer_penalty he he' i j k hne]

private theorem alphabet_int {Z : Mat₂} (h : ProductAlphabet (k := Fin 2) Z) (i j : Fin 2) :
    ∃ k : ℤ, (k:ℝ) = Z i j := by
  rcases alphabet_entry h i j with e | e | e | e | e <;> rw [e]
  exacts [⟨-2, by norm_num⟩, ⟨-1, by norm_num⟩, ⟨0, by norm_num⟩, ⟨1, by norm_num⟩,
    ⟨2, by norm_num⟩]

private theorem adjacent_other_bound {e : ℝ} (he : 0 < e) (he' : e ≤ 1/20) {Z : Mat₂}
    (hZ : ProductAlphabet (k := Fin 2) Z) (hne : Z ≠ adjacentCode) :
    4*(1/2-e)^2+2*e ≤ matrixLoss (adjacentTarget e) Z := by
  let q := (1/2-e)^2
  let K := adjacentTarget e
  have per (i j : Fin 2) : q ≤ (K i j-Z i j)^2 ∧
      (Z i j ≠ adjacentCode i j → q+2*e ≤ (K i j-Z i j)^2) := by
    obtain ⟨k, hk⟩ := alphabet_int hZ i j
    by_cases hc : k = adjacentIntegers i j
    · subst k
      have hz : Z i j = adjacentCode i j := hk.symm.trans (adjacent_cast i j)
      constructor
      · rw [← hk, ← sq_abs]
        exact (congrArg (fun x : ℝ ↦ x^2) (adjacent_distance he' i j)).symm.le
      · exact fun hn ↦ (hn hz).elim
    · have hcost := adjacent_integer_penalty he he' i j k hc
      rw [hk] at hcost
      exact ⟨(le_add_of_nonneg_right (by linarith : 0 ≤ 2*e)).trans hcost, fun _ ↦ hcost⟩
  have hd : ∃ i j, Z i j ≠ adjacentCode i j := by
    by_contra! hall
    exact hne (Matrix.ext hall)
  obtain ⟨i,j,hd⟩ := hd
  have gap := (per i j).2 hd
  change 4*q+2*e ≤ matrixLoss K Z
  simp only [matrixLoss, Fin.sum_univ_two]
  fin_cases i <;> fin_cases j <;> dsimp at gap <;>
    linarith only [(per 0 0).1, (per 0 1).1, (per 1 0).1, (per 1 1).1, gap]

private theorem adjacent_alphabet : ProductAlphabet (k := Fin 2) adjacentCode := by
  have h : TernaryMatrix adjacentFactor := by
    intro i j
    fin_cases i <;> fin_cases j <;> norm_num [adjacentFactor]
  refine ⟨adjacentFactor, adjacentFactor, h, h, ?_⟩
  norm_num [adjacentFactor, adjacentCode, mul_two]

private theorem next_chart {e : ℝ} (he : 0 < e) (he' : e ≤ 1/20) :
    Attainable (adjacentTarget e) (!![1,1;1,1] : Mat₂) := by
  refine ⟨1, adjacentTarget e, Matrix.one_mul _, ?_⟩
  have hI : roundMatrix (1:Mat₂) = 1 := by
    ext i j
    fin_cases i <;> fin_cases j <;> norm_num [ternary, Matrix.one_apply]
  rw [hI, Matrix.one_mul, adjacentTarget, round_two,
    (ternary_eq_one_iff _).2 (by linarith : 1/2 < 3/2+e),
    (ternary_eq_one_iff _).2 (by linarith : 1/2 < 3/2-e),
    (ternary_eq_one_iff _).2 (by linarith : 1/2 < 1/2+e)]

theorem adjacent_distortion {e : ℝ} (he : 0 < e) (he' : e ≤ 1/20) :
    IsLeast (alphabetLosses (adjacentTarget e)) (4*(1/2-e)^2) ∧
    IsLeast (attainableLosses (adjacentTarget e)) (4*(1/2-e)^2+2*e) ∧
    UniqueNearest (adjacentTarget e) adjacentCode := by
  have hc : matrixLoss (adjacentTarget e) adjacentCode = 4*(1/2-e)^2 := by
    rw [adjacentTarget, adjacentCode, loss_two]
    ring
  have hnext : matrixLoss (adjacentTarget e) (!![1,1;1,1] : Mat₂) = 4*(1/2-e)^2+2*e := by
    rw [adjacentTarget, loss_two]
    ring
  refine ⟨⟨⟨_, adjacent_alphabet, hc⟩, ?_⟩, ⟨⟨_, next_chart he he', hnext⟩, ?_⟩,
    ⟨adjacent_alphabet, ?_⟩⟩
  · rintro _ ⟨Z, hZ, rfl⟩
    by_cases hz : Z = adjacentCode
    · rw [hz, hc]
    · linarith only [he, adjacent_other_bound he he' hZ hz]
  · rintro _ ⟨Z,hZ,rfl⟩
    apply adjacent_other_bound he he' (attainable_mem_alphabet hZ)
    rintro rfl
    exact adjacent_unattainable he he' hZ
  · intro Z hZ hne
    rw [hc]
    linarith only [he, adjacent_other_bound he he' hZ hne]

end FixedGridQuantization.Coupled

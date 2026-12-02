module

public import FixedGridQuantization.Ternary
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! A positive two-by-two subblock bounds a diagonal using its opposite pairs
of off-diagonal channel sums. -/

@[expose] public section

namespace GaugeFloors

open scoped BigOperators

private theorem diagonal_from_offDiagonal {k : Type*} [Fintype k] [Nonempty k] (strict : Bool)
    (X : Matrix (Fin 2) k ℝ) (Y : Matrix k (Fin 2) ℝ) (h : ℝ)
    (hX : ∀ i j, if strict then 1/2 < X i j else 1/2 ≤ X i j)
    (hY : ∀ i j, if strict then 1/2 < Y i j else 1/2 ≤ Y i j)
    (h01 : (X*Y) 0 1 ≤ h) (h10 : (X*Y) 1 0 ≤ h) :
    ∃ i, if strict then (X*Y) i i < h+(h-(Fintype.card k : ℝ)/4)^2
      else (X*Y) i i ≤ h+(h-(Fintype.card k : ℝ)/4)^2 := by
  let a (i : Fin 2) := ∑ l : k, (X i l-1/2)
  let b (j : Fin 2) := ∑ l : k, (Y l j-1/2)
  let int (i j : Fin 2) := ∑ l : k, (X i l-1/2)*(Y l j-1/2)
  let m := (Fintype.card k : ℝ)/4
  have hx (i l) : 0 ≤ X i l-1/2 := sub_nonneg.mpr (by
    cases strict
    · exact hX i l
    · exact (show 1/2 < X i l from hX i l).le)
  have hy (l j) : 0 ≤ Y l j-1/2 := sub_nonneg.mpr (by
    cases strict
    · exact hY l j
    · exact (show 1/2 < Y l j from hY l j).le)
  have ha (i) : 0 ≤ a i := Finset.sum_nonneg fun l _ ↦ hx i l
  have hb (j) : 0 ≤ b j := Finset.sum_nonneg fun l _ ↦ hy l j
  have hInt (i j : Fin 2) : 0 ≤ int i j := Finset.sum_nonneg fun l _ ↦ mul_nonneg (hx i l) (hy l j)
  have hintUpper (i j : Fin 2) : int i j ≤ a i*b j := by
    dsimp [int,a]
    rw [Finset.sum_mul]
    exact Finset.sum_le_sum fun l _ ↦ mul_le_mul_of_nonneg_left
      (Finset.single_le_sum (fun j' _ ↦ hy j' j) (Finset.mem_univ l)) (hx i l)
  have formula (i j) : (X*Y) i j = m+(a i+b j)/2+int i j := by
    dsimp [m,a,b,int]
    rw [show (Fintype.card k : ℝ)/4 = ∑ _ : k, (1/4 : ℝ) by
      simp [div_eq_mul_inv]]
    simp only [Matrix.mul_apply, div_eq_mul_inv, add_mul, Finset.sum_mul, ← Finset.sum_add_distrib]
    apply Finset.sum_congr rfl
    intro l _
    ring
  have hbase : m ≤ h := by linarith [formula 0 1, hInt 0 1, ha 0, hb 1]
  have main {i : Fin 2} (hbound : a i+b i ≤ 2*(h-m)) :
      (X*Y) i i ≤ h+(h-m)^2 := by
    have hsq := pow_le_pow_left₀
      (show 0 ≤ (a i+b i)/2 by linarith [ha i,hb i])
      (show (a i+b i)/2 ≤ h-m by linarith) 2
    nlinarith only [hsq, hintUpper i i, formula i i, hbound, sq_nonneg (a i-b i)]
  cases strict
  · have hsum : (a 0+b 0)+(a 1+b 1) ≤ 4*(h-m) :=
      by linarith [formula 0 1, formula 1 0, hInt 0 1, hInt 1 0]
    by_cases h0 : a 0+b 0 ≤ 2*(h-m)
    · exact ⟨0,main h0⟩
    · exact ⟨1,main (by linarith [lt_of_not_ge h0])⟩
  · have hi (i j) : 0 < int i j := by
      dsimp [int]
      refine Finset.sum_pos (fun l _ ↦ ?_) Finset.univ_nonempty
      exact mul_pos (sub_pos.mpr (hX i l)) (sub_pos.mpr (hY l j))
    have hsum : (a 0+b 0)+(a 1+b 1) < 4*(h-m) :=
      by linarith [formula 0 1, formula 1 0, hi 0 1, hi 1 0]
    have sharp {i : Fin 2} (hbound : a i+b i < 2*(h-m)) :
        (X*Y) i i < h+(h-m)^2 := by
      have hsq := pow_le_pow_left₀
        (show 0 ≤ (a i+b i)/2 by linarith [ha i,hb i])
        (show (a i+b i)/2 ≤ h-m by linarith) 2
      nlinarith only [hsq,hintUpper i i,formula i i,hbound,sq_nonneg (a i-b i)]
    by_cases h0 : a 0+b 0 < 2*(h-m)
    · exact ⟨0,sharp h0⟩
    · exact ⟨1,sharp (by linarith [le_of_not_gt h0])⟩

theorem positive_block_diagonal_bound {k : Type*} [Fintype k] [Nonempty k]
    (X : Matrix (Fin 2) k ℝ) (Y : Matrix k (Fin 2) ℝ) (h : ℝ)
    (hX : ∀ i j, 1/2 ≤ X i j) (hY : ∀ i j, 1/2 ≤ Y i j)
    (h01 : (X*Y) 0 1 ≤ h) (h10 : (X*Y) 1 0 ≤ h) :
    ∃ i, (X*Y) i i ≤ h+(h-(Fintype.card k : ℝ)/4)^2 :=
  diagonal_from_offDiagonal false X Y h hX hY h01 h10

theorem positive_block_diagonal_strict {k : Type*} [Fintype k] [Nonempty k]
    (X : Matrix (Fin 2) k ℝ) (Y : Matrix k (Fin 2) ℝ) (h : ℝ)
    (hX : ∀ i j, 1/2 < X i j) (hY : ∀ i j, 1/2 < Y i j)
    (h01 : (X*Y) 0 1 ≤ h) (h10 : (X*Y) 1 0 ≤ h) :
    ∃ i, (X*Y) i i < h+(h-(Fintype.card k : ℝ)/4)^2 :=
  diagonal_from_offDiagonal true X Y h hX hY h01 h10

end GaugeFloors

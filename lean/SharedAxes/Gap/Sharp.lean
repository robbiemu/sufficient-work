module

public import SharedAxes.Gap.Line
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Both constants are attained with two unit lines at angle π/4, at the original
width. The output and input bases may all be the identity. -/

@[expose] public section

noncomputable section

namespace SharedAxes.Gap

open Matrix Finset

variable {m n k : ℕ}

namespace Example

def first : Matrix (Fin 2) (Fin 1) ℝ := Matrix.of fun _ _ ↦ Real.sqrt 2 / 2

def second : Matrix (Fin 2) (Fin 1) ℝ := Matrix.of fun i _ ↦ if i = 0 then 1 else 0

theorem first_unit : energy (first.col 0) = 1 := by
  simp [first,energy,div_pow,Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 2)]
  norm_num

theorem second_unit : energy (second.col 0) = 1 := by
  simp [second,energy]

def skew : Matrix (Fin 2) (Fin 2) ℝ := !![0,-(1/2);1/2,0]

theorem skew_eq : bracket (gram first) (gram second) = skew := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    norm_num [skew,bracket,gram,first,second,Matrix.mul_apply,Fin.sum_univ_two,Function.swap] <;>
    nlinarith [Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 2)]

theorem skew_nuclear : nuclearNorm skew = 1 := by
  have hm : PartialMatching skew := by
    constructor <;> intro i j k <;> fin_cases i <;> fin_cases j <;> fin_cases k <;>
      norm_num [skew]
  rw [nuclear_of_matching hm]
  norm_num [entrySum,Fin.sum_univ_two,skew]

theorem skew_frobenius : frobenius skew = Real.sqrt 2 / 2 := by
  apply (sq_eq_sq₀ (frobenius_nn _) (by positivity)).mp
  rw [frobenius_sq]
  norm_num [pairing,skew,Fin.sum_univ_two,div_pow,Real.sq_sqrt]

theorem attainable :
    ∃ π : Policy (1 : Matrix (Fin 2) (Fin 2) ℝ) first second,
      π.lossOne = beta ∧ π.lossTwo = 0 := by
  have hf := unit_line first first_unit
  have hs := unit_line second second_unit
  obtain ⟨π,_,_,_,l₁,l₂⟩ :=
    realize_entry_floors (1 : Matrix (Fin 2) (Fin 2) ℝ) first second
      (by simpa using hf.1) (by simpa using hs.1) 1 1 1 (fun _ ↦ 1) 1 (by simp) (by simp)
  have entry₁ : entrySum first = Real.sqrt 2 := by
    simp [entrySum,first]
    rw [abs_of_nonneg (by positivity)]
    ring
  have entry₂ : entrySum second = 1 := by simp [entrySum,second,Fin.sum_univ_two]
  rw [entryFloor_inAxes,Matrix.one_mul] at l₁ l₂
  refine ⟨π,?_,?_⟩
  · simpa [inAxes,hf.2.2.1,entry₁,beta] using l₁
  · simpa [inAxes,hs.2.2.1,entry₂] using l₂

theorem example_cost :
    ∃ π : Policy (1 : Matrix (Fin 2) (Fin 2) ℝ) first second,
      π.lossOne = beta ∧ π.lossTwo = 0 ∧ cost first second π.lossOne π.lossTwo = beta := by
  obtain ⟨π,h₁,h₂⟩ := attainable
  exact ⟨π,h₁,h₂,by simp [cost,h₁,h₂,unit_width second second_unit,
    (unit_line first first_unit).2.1,(unit_line first first_unit).2.2.2,
    (unit_line second second_unit).2.2.2]⟩

end Example

end SharedAxes.Gap

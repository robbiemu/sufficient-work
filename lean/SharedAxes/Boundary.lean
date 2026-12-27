module

public import SharedAxes.Geometry.Nuclear
public import SharedAxes.Attainment
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! The scalar boundary in the discussion. Correct adjacent marginals need
not center the product, even at one shared scalar and two identical tasks. -/

@[expose] public section

noncomputable section

namespace SharedAxes.Boundary

open Matrix Finset

open GaugeFloors.Stochastic FixedGridQuantization

def fair : Law (Fin 2) where
  mass _ := 1/2
  nonneg _ := by norm_num
  total := by norm_num [Fin.sum_univ_two]

def half : Matrix (Fin 1) (Fin 1) ℝ := Matrix.of fun _ _ ↦ 1/2

def bit (j : Fin 2) : Rounding fair half where
  code i := Matrix.of fun _ _ ↦ if i = j then 1 else 0
  adjacent := by
    intro i _ _
    by_cases e : i = j <;> norm_num [Adjacent, half, e]
  marginal := by
    intro _ _
    fin_cases j <;> norm_num [fair, Law.expect,Fin.sum_univ_two,clip,half]

/-- Use the same bit as the weight and its complement for both inputs. -/
theorem complementary :
    UnitEntries half ∧
    (∀ i, (bit 0).code i * (bit 1).code i = 0) ∧
    ¬ ProductMean (half * half) (bit 0) (bit 1) ∧
    coupledRisk (half * half) (bit 0) (bit 1) = 1/16 ∧
    nuclearFloor (half * half) = 3/16 := by
  have hz (i) : (bit 0).code i * (bit 1).code i = 0 := by
    ext
    fin_cases i <;> norm_num [bit,Matrix.mul_apply]
  refine ⟨fun _ _ ↦ by norm_num [half],hz,?_,?_,?_⟩
  · intro h
    have h' := h 0 0
    simp only [hz] at h'
    norm_num [Law.expect_const,half,Matrix.mul_apply] at h'
  · norm_num [coupledRisk,cost,hz,matrixLoss,half,Matrix.mul_apply,Law.expect_const]
  · have hm : PartialMatching (half * half) :=
      ⟨fun _ _ _ _ _ ↦ Subsingleton.elim _ _,fun _ _ _ _ _ ↦ Subsingleton.elim _ _⟩
    rw [nuclearFloor,nuclear_of_matching hm]
    norm_num [half,Matrix.mul_apply,entrySum,pairing]

end SharedAxes.Boundary

module

public import FixedGridQuantization.Coupled.Box
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.NormNum

/-! The rational Gram-matched pair and its distinct attainable losses. -/

@[expose] public section

namespace FixedGridQuantization.Coupled

abbrev QMat₂ := Matrix (Fin 2) (Fin 2) ℚ

def gramTarget₀ : QMat₂ := !![98/50, 65/50; 65/50, 96/50]

def gramRotation : QMat₂ := !![26243/26245, -324/26245; 324/26245, 26243/26245]

def gramTarget₁ : QMat₂ := gramRotation * gramTarget₀

noncomputable def realify (M : QMat₂) : Mat₂ := M.map ((↑) : ℚ → ℝ)

private theorem gram₀_coordinates : realify gramTarget₀ =
    (!![49/25, 13/10; 13/10, 48/25] : Mat₂) := by
  ext i j
  fin_cases i <;> fin_cases j <;> norm_num [realify, gramTarget₀]

private theorem gram₁_coordinates : realify gramTarget₁ =
    (!![1275377/656125, 1674691/1312250; 1737547/1312250, 1270194/656125] : Mat₂) := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    norm_num [realify, gramTarget₁, gramRotation, gramTarget₀, Matrix.mul_apply, Fin.sum_univ_two]

/-- Full rank, strict entrywise range and equality of the right Gram for rational targets. -/
theorem gram_matched_geometry :
    gramTarget₀.det = 5183/2500 ∧ gramTarget₁.det = 5183/2500 ∧
    gramTarget₀.transpose * gramTarget₀ = gramTarget₁.transpose * gramTarget₁ ∧
    ∀ i j, gramTarget₀ i j ∈ Set.Ioo 0 2 ∧ gramTarget₁ i j ∈ Set.Ioo 0 2 := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · norm_num [gramTarget₀, Matrix.det_fin_two]
  · norm_num [gramTarget₁, gramRotation, gramTarget₀, Matrix.det_fin_two,
      Matrix.mul_apply, Fin.sum_univ_two]
  · ext i j
    fin_cases i <;> fin_cases j <;>
      norm_num [gramTarget₁, gramRotation, gramTarget₀, Matrix.mul_apply, Fin.sum_univ_two]
  · intro i j
    fin_cases i <;> fin_cases j <;>
      norm_num [Set.mem_Ioo, gramTarget₁, gramRotation, gramTarget₀, Matrix.mul_apply, Fin.sum_univ_two]

private theorem unique_full_of_box {a b c d : ℝ} (h : Box a b c d)
    (hgap : fullLoss a b c d < boxOtherLoss a b c d) :
    UniqueNearest (!![a, b; c, d] : Mat₂) (allMaximum (Fin 2)) := by
  refine ⟨allMaximum_alphabet, fun Z hZ hne ↦ ?_⟩
  rw [fullLoss_eq]
  exact hgap.trans_le (box_other_bound h hZ hne)

/-- Both have the same unique alphabet optimum, while their attainable errors differ. -/
theorem gram_matched_losses :
    UniqueNearest (realify gramTarget₀) (allMaximum (Fin 2)) ∧
    UniqueNearest (realify gramTarget₁) (allMaximum (Fin 2)) ∧
    IsLeast (alphabetLosses (realify gramTarget₀)) (247/250) ∧
    IsLeast (alphabetLosses (realify gramTarget₁)) (247/250) ∧
    IsLeast (attainableLosses (realify gramTarget₀)) (247/250) ∧
    IsLeast (attainableLosses (realify gramTarget₁)) (278301/262450) := by
  rw [gram₀_coordinates, gram₁_coordinates]
  have h₀ : Box (49/25) (13/10) (13/10) (48/25) := by constructor <;> norm_num
  have h₁ : Box (1275377/656125) (1674691/1312250) (1737547/1312250) (1270194/656125) := by
    constructor <;> norm_num
  have hopt₀ := four_dimensional_box h₀
  have hopt₁ := four_dimensional_box h₁
  norm_num [gamma_strict_test h₀.sector, fullLoss, boxOtherLoss, min_def] at hopt₀
  norm_num [gamma_strict_test h₁.sector, fullLoss, boxOtherLoss, min_def] at hopt₁
  exact ⟨unique_full_of_box h₀ (by norm_num [fullLoss, boxOtherLoss, min_def]),
    unique_full_of_box h₁ (by norm_num [fullLoss, boxOtherLoss, min_def]),
    hopt₀.1, hopt₁.1, hopt₀.2, hopt₁.2⟩

end FixedGridQuantization.Coupled

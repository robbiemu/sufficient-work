module

public import GaugeFloors.Singular.Cells
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.NormNum.RealSqrt
import Mathlib.Tactic.Ring

/-! Rank-one real pairs for each reduced rank-one radius. Their rounded
products are the aligned atlas symbols. At radius two we use the orthogonally
equivalent all-ones representative already present in the atlas. -/

@[expose] public section

namespace GaugeFloors.Singular

open Atlas Matrix FixedGridQuantization Real

private noncomputable def chartLeft (i : Row) (m : ℝ) : M₂ :=
  match i with
  | .p0_0 => !![1/4,0;0,0]
  | .p1_0 => !![√m,0;0,0]
  | .p2_0 => !![1,0;0,0]
  | .p4_0 => !![1,0;1,0]
  | .p5_0 | .p10_0 => !![2,2/3;1,1/3]
  | .p8_0 => !![1,1;0,0]
  | _ => 0

private noncomputable def chartRight (i : Row) (m : ℝ) : M₂ :=
  match i with
  | .p0_0 => !![4*m,0;0,0]
  | .p1_0 => !![√m,0;0,0]
  | .p2_0 => !![√2/2*m,√2/2*m;0,0]
  | .p4_0 => !![m/2,m/2;0,0]
  | .p5_0 => !![(3/20)*√5*m,0;(3/20)*√5*m,0]
  | .p8_0 => .of fun _ _ ↦ √2/4*m
  | .p10_0 => .of fun _ _ ↦ (3/40)*√10*m
  | _ => 0

private theorem chart_determinants (i : Row) (m : ℝ) :
    (chartLeft i m).det = 0 ∧ (chartRight i m).det = 0 := by
  cases i <;> constructor <;> norm_num [chartLeft, chartRight, Matrix.det_fin_two]

private theorem chart_product {m : ℝ} (hm : 0 ≤ m) {i : Row} (h : (profile i).2 = 0) :
    chartLeft i m * chartRight i m = target i m 0 := by
  cases i <;> norm_num [profile] at h
  all_goals
    ext u v
    simp only [Matrix.mul_apply, Fin.sum_univ_two]
    fin_cases u <;> fin_cases v <;>
      norm_num [chartLeft, chartRight, target, Real.mul_self_sqrt hm] <;> ring

private theorem chart_rounds {m : ℝ} (hm : 0 ≤ m) {i : Row} (hc : OnReducedCell m 0 (profile i)) :
    roundMatrix (chartLeft i m) * roundMatrix (chartRight i m) = symbol i := by
  have h := reduced_cell_rank_one hm hc
  have ht := rank_one_rounding_thresholds hm hc
  cases i <;> norm_num [profile] at h
  all_goals
    ext u v
    simp only [Matrix.mul_apply, Fin.sum_univ_two, roundMatrix_apply]
    fin_cases u <;> fin_cases v <;> norm_num [chartLeft, chartRight, symbol, ternary]
    all_goals split_ifs <;> norm_num at *
    all_goals linarith

/-- Genuine singular factors produce the atlas representative at its exact
spectral loss, on every boundary and tie of every reduced rank-one cell. -/
theorem singular_chart {m : ℝ} (hm : 0 ≤ m) {i : Row} (hc : OnReducedCell m 0 (profile i)) :
    ∃ X Y : M₂, X.det = 0 ∧ Y.det = 0 ∧ HasSpectrum (X*Y) m 0 ∧
      HasProfile (roundMatrix X*roundMatrix Y) (profile i) ∧
      matrixLoss (X*Y) (roundMatrix X*roundMatrix Y) = siteLoss m 0 (profile i) := by
  refine ⟨chartLeft i m, chartRight i m, (chart_determinants i m).1, (chart_determinants i m).2, ?_⟩
  rw [chart_product hm (reduced_cell_rank_one hm hc), chart_rounds hm hc]
  exact ⟨target_spectrum i le_rfl hm, symbol_profile i, target_loss i m 0⟩

/-- The regular atlas also covers a singular target with an invertible supplied
left factor, since each of its fourteen left factors is invertible. -/
theorem invertible_left_chart {m : ℝ} (hm : 0 ≤ m) {i : Row} (hc : OnReducedCell m 0 (profile i)) :
    ∃ X Y : M₂, X.det ≠ 0 ∧ Y.det = 0 ∧ HasSpectrum (X*Y) m 0 ∧
      HasProfile (roundMatrix X*roundMatrix Y) (profile i) ∧
      matrixLoss (X*Y) (roundMatrix X*roundMatrix Y) = siteLoss m 0 (profile i) := by
  have hx : (left i).det ≠ 0 := by cases i <;> norm_num [left, Matrix.det_fin_two]
  have hy : (right i m 0).det = 0 := by
    have hdet := (target_spectrum i (le_refl (0 : ℝ)) hm).2.2.2
    rw [← exact_product i m 0, Matrix.det_mul, mul_zero] at hdet
    exact (mul_eq_zero.mp (abs_eq_zero.mp hdet.symm)).resolve_left hx
  refine ⟨left i, right i m 0, hx, hy, ?_⟩
  rw [exact_product, right_rounds i le_rfl hm hc, rounded_product]
  exact ⟨target_spectrum i le_rfl hm, symbol_profile i, target_loss i m 0⟩

end GaugeFloors.Singular

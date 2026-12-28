module

public import ProbeLimits.Coverage.Geometry.Rows

/-! Centering the two top sets. Their last two coordinates are explicit functions
of the signing. Centering removes the common height from the first coordinate. -/

@[expose] public section

noncomputable section

namespace ProbeLimits.Coverage.Geometry

open Finset Neighbors FullPanels

set_option maxRecDepth 2048

abbrev leftCenter (s : Signs) := center insiders (candidate s)
abbrev rightCenter (s : Signs) := center reference (candidate s)

def shift (s : Signs) : ℝ := ((s.card : ℝ) - 32) / 2

theorem coordinate (T : Finset Id) (s : Signs) (j : Fin 5) :
    center T (candidate s) j = center T (fun i ↦ candidate s i j) := by
  change (PiLp.projₗ (𝕜 := ℝ) 2 (fun _ : Fin 5 ↦ ℝ) j) (∑ i, coefficient T i • candidate s i) = _
  rw [map_sum]
  rfl

private theorem indicator_sum (U T : Finset Id) (v : ℝ) :
    (∑ i ∈ T, if i ∈ U then v else 0) = ((T ∩ U).card : ℝ) * v := by
  rw [← sum_filter]
  rw [show T.filter (· ∈ U) = T ∩ U by ext i; simp]
  simp

private theorem indicator_center (T U : Finset Id) (v : ℝ) :
    center T (fun i ↦ if i ∈ U then v else 0) =
      ((T ∩ U).card : ℝ) * v - (1/4) * ((U.card : ℝ) * v) := by
  rw [center_eq, indicator_sum, indicator_sum]
  simp

theorem coefficient_scale (i : Id) : coefficient insiders i * b i = 1/4 := by
  by_cases h : i ∈ insiders <;> norm_num [coefficient, b, h]

theorem sign_sum (s : Signs) : (∑ i, sigma s i) = 2 * (s.card : ℝ) - 64 := by
  have split (i : Id) : sigma s i = (if i ∈ s then (2 : ℝ) else 0) - 1 := by
    by_cases h : i ∈ s <;> norm_num [sigma, h]
  simp_rw [split]
  rw [sum_sub_distrib, indicator_sum]
  simp [mul_comm]

private theorem inside_fourth (s : Signs) :
    center insiders (fun i ↦ b i * sigma s i) = shift s := by
  simp only [center, smul_eq_mul, ← mul_assoc, coefficient_scale, ← mul_sum, sign_sum, shift]
  ring

theorem fourth_left (s : Signs) : leftCenter s 3 = shift s := by
  rw [coordinate]
  exact inside_fourth s

theorem fourth_right (s : Signs) :
    rightCenter s 3 = shift s - sigma s (.inr 0) - sigma s (.inl 15) / 3 := by
  rw [coordinate]
  change center reference (fun i ↦ b i * sigma s i) = _
  rw [center_exchange, inside_fourth]
  norm_num [b, insiders, headSet]
  ring

private theorem inside_fifth : center insiders a = 1/100 := by
  let h : ℝ := (100 + 4 * (1/100)) / 45
  have split (i : Id) :
      a i = (if i ∈ common then h else 0) + (if i ∈ ({.inr 0} : Finset Id) then 100 else 0) := by
    by_cases e : i = .inr 0
    · subst i
      simp [a, common, insiders, headSet]
    · by_cases hi : i ∈ common <;> simp [a, hi, e, h]
  have add_center (f g : Id → ℝ) :
      center insiders (fun i ↦ f i + g i) = center insiders f + center insiders g := by
    simp [center, smul_eq_mul, mul_add, sum_add_distrib]
  rw [funext split, add_center, indicator_center, indicator_center]
  have c : common.card = 15 := by decide +kernel
  have cin : (insiders ∩ common).card = 15 := by decide +kernel
  have cout : (insiders ∩ {(.inr 0 : Id)}).card = 0 := by decide +kernel
  norm_num [c, cin, cout, h]

theorem fifth_left (s : Signs) : leftCenter s 4 = 1/100 := by
  rw [coordinate]
  exact inside_fifth

theorem fifth_right (s : Signs) : rightCenter s 4 = 100 + 1/100 := by
  rw [coordinate]
  change center reference a = _
  rw [center_exchange, inside_fifth]
  norm_num [a, common, insiders, headSet]

theorem center_z : center insiders z = 11/1000000 ∧ center reference z = 12/1000000 := by
  have both : (insiders ∩ reference).card = 15 := by decide +kernel
  unfold z
  rw [indicator_center, indicator_center]
  simp [both, exchanged_card]
  norm_num

private theorem centered_deviation (T : Finset Id) (hc : T.card = 16)
    (f : Id → ℝ) (base bound : ℝ) (small : ∀ i, |f i - base| ≤ bound) :
    |center T f| ≤ 24 * bound := by
  have shift_eq : center T f = center T (fun i ↦ f i - base) := by
    simp [center_eq, sum_sub_distrib, hc, smul_eq_mul]
    ring
  rw [shift_eq]
  calc
    |center T (fun i ↦ f i - base)| ≤ ∑ i, |coefficient T i * (f i - base)| :=
      abs_sum_le_sum_abs _ _
    _ ≤ ∑ i, |coefficient T i| * bound := by
      apply sum_le_sum
      intro i _
      rw [abs_mul]
      exact mul_le_mul_of_nonneg_left (small i) (abs_nonneg _)
    _ = _ := by rw [← sum_mul, weight_sum T hc]

/-- Absolute sum of the first three centered coordinates, which also bounds their
Euclidean norm. -/
def front (u : Five) : ℝ := |u 0| + |u 1| + |u 2|

private theorem first_three (T : Finset Id) (hc : T.card = 16) (s : Signs)
    (hz : |center T z| ≤ 12/1000000) : front (center T (candidate s)) < 15/1000000 := by
  have hx := centered_deviation T hc x R (2/100000000) (fun i ↦ by
    rw [abs_of_nonpos (sub_nonpos.mpr (x_bounds i).2.le)]
    linarith only [(x_bounds i).1])
  have hy := centered_deviation T hc y 0 (64/1000000000) (fun i ↦ by
    simpa only [sub_zero, abs_of_pos (y_bounds i).1] using (y_bounds i).2)
  unfold front
  rw [coordinate, coordinate, coordinate]
  change |center T x| + |center T y| + |center T z| < _
  linarith

theorem front_left (s : Signs) : front (leftCenter s) < 15/1000000 := by
  apply first_three _ insiders_card
  rw [center_z.1]
  norm_num

theorem front_right (s : Signs) : front (rightCenter s) < 15/1000000 := by
  apply first_three _ (exchanged_card ..)
  rw [center_z.2]
  norm_num

end ProbeLimits.Coverage.Geometry

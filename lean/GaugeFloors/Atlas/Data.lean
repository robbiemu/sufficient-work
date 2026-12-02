module

public import GaugeFloors.Rotations
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum.RealSqrt
import Mathlib.Tactic.Ring

/-! The fourteen matrices of Appendix A. The two real matrices in each chart are
written entrywise in the ordered spectral coordinates `m,d`. -/

@[expose] public section

namespace GaugeFloors.Atlas

open Matrix FixedGridQuantization Real

/-- A row of the reduced atlas, labelled by squared norm and determinant magnitude. -/
inductive Row where
  | p0_0 | p1_0 | p2_0 | p2_1 | p3_1 | p4_0 | p4_2 | p5_0 | p6_1 | p6_2 | p7_1 | p8_0 | p8_4 | p10_0

/-- The squared norm and absolute determinant of the tabulated product. -/
noncomputable def profile (i : Row) : Profile :=
  match i with
  | .p0_0 => (0, 0)
  | .p1_0 => (1, 0)
  | .p2_0 => (2, 0)
  | .p2_1 => (2, 1)
  | .p3_1 => (3, 1)
  | .p4_0 => (4, 0)
  | .p4_2 => (4, 2)
  | .p5_0 => (5, 0)
  | .p6_1 => (6, 1)
  | .p6_2 => (6, 2)
  | .p7_1 => (7, 1)
  | .p8_0 => (8, 0)
  | .p8_4 => (8, 4)
  | .p10_0 => (10, 0)

/-- The prescribed ternary product Z. -/
noncomputable def symbol (i : Row) : M₂ :=
  match i with
  | .p0_0 => !![0, 0; 0, 0]
  | .p1_0 => !![1, 0; 0, 0]
  | .p2_0 => !![1, 1; 0, 0]
  | .p2_1 => !![1, 0; 0, 1]
  | .p3_1 => !![1, 1; 1, 0]
  | .p4_0 => !![1, 1; 1, 1]
  | .p4_2 => !![1, 1; 1, -1]
  | .p5_0 => !![2, 0; 1, 0]
  | .p6_1 => !![2, 1; 1, 0]
  | .p6_2 => !![2, 1; 0, 1]
  | .p7_1 => !![2, 1; 1, 1]
  | .p8_0 => !![2, 2; 0, 0]
  | .p8_4 => !![2, 0; 0, 2]
  | .p10_0 => !![2, 2; 1, 1]

/-- The fixed real left factor X. -/
noncomputable def left (i : Row) : M₂ :=
  match i with
  | .p0_0 => !![2, 0; 0, 2]
  | .p1_0 => !![3/4, 0; 0, 3/2]
  | .p2_0 => !![1, 0; 0, 1]
  | .p2_1 => !![3/4, 0; 0, 3/4]
  | .p3_1 => !![1, 0; 0, 1]
  | .p4_0 => !![1, 0; 0, 1]
  | .p4_2 => !![1, 0; 0, 1]
  | .p5_0 => !![1, 1; 0, 1]
  | .p6_1 => !![1, 1; 1, 0]
  | .p6_2 => !![1, 1; 1, -1]
  | .p7_1 => !![1, 4/3; 4/3, -1/3]
  | .p8_0 => !![1, 1; 1/3, -1/3]
  | .p8_4 => !![1, 1; 1, -1]
  | .p10_0 => !![2/3, 2/3; 4/3, -1/3]

/-- The prescribed code of the right factor. -/
noncomputable def rightCode (i : Row) : M₂ :=
  match i with
  | .p0_0 => !![0, 0; 0, 0]
  | .p1_0 => !![1, 0; 0, 0]
  | .p2_0 => !![1, 1; 0, 0]
  | .p2_1 => !![1, 0; 0, 1]
  | .p3_1 => !![1, 1; 1, 0]
  | .p4_0 => !![1, 1; 1, 1]
  | .p4_2 => !![1, 1; 1, -1]
  | .p5_0 => !![1, 0; 1, 0]
  | .p6_1 => !![1, 0; 1, 1]
  | .p6_2 => !![1, 1; 1, 0]
  | .p7_1 => !![1, 1; 1, 0]
  | .p8_0 => !![1, 1; 1, 1]
  | .p8_4 => !![1, 1; 1, -1]
  | .p10_0 => !![1, 1; 1, 1]

/-- The aligned target mA+dB from the two singular outer products. -/
noncomputable def target (i : Row) (m d : ℝ) : M₂ :=
  match i with
  | .p0_0 => !![m, 0; 0, d]
  | .p1_0 => !![m, 0; 0, d]
  | .p2_0 => !![(√2/2)*m, (√2/2)*m; (-√2/2)*d, (√2/2)*d]
  | .p2_1 => !![m, 0; 0, d]
  | .p3_1 => !![(1/2 + √5/10)*m + (-1/2 + √5/10)*d, (√5/5)*m + (√5/5)*d; (√5/5)*m + (√5/5)*d, (1/2 - √5/10)*m + (-1/2 - √5/10)*d]
  | .p4_0 => !![(1/2)*m + (1/2)*d, (1/2)*m + (-1/2)*d; (1/2)*m + (-1/2)*d, (1/2)*m + (1/2)*d]
  | .p4_2 => !![(√2/2)*m, (√2/2)*d; (√2/2)*m, (-√2/2)*d]
  | .p5_0 => !![(2/5*√5)*m, (-√5/5)*d; (√5/5)*m, (2/5*√5)*d]
  | .p6_1 => !![(1/2 + √2/4)*m + (-1/2 + √2/4)*d, (√2/4)*m + (√2/4)*d; (√2/4)*m + (√2/4)*d, (1/2 - √2/4)*m + (-1/2 - √2/4)*d]
  | .p6_2 => !![(√2/4 + 3/20*√10)*m + (-√2/4 + 3/20*√10)*d, (√2/4 + √10/20)*m + (-√2/4 + √10/20)*d; (√2/4 - √10/20)*m + (-√2/4 - √10/20)*d, (-√2/4 + 3/20*√10)*m + (√2/4 + 3/20*√10)*d]
  | .p7_1 => !![(1/2 + √5/10)*m + (1/2 - √5/10)*d, (√5/5)*m + (-√5/5)*d; (√5/5)*m + (-√5/5)*d, (1/2 - √5/10)*m + (1/2 + √5/10)*d]
  | .p8_0 => !![(√2/2)*m, (√2/2)*m; (-√2/2)*d, (√2/2)*d]
  | .p8_4 => !![m, 0; 0, d]
  | .p10_0 => !![(√10/5)*m + (√10/10)*d, (√10/5)*m + (-√10/10)*d; (√10/10)*m + (-√10/5)*d, (√10/10)*m + (√10/5)*d]

/-- The real factor Y obtained by applying the inverse of X to the aligned target. -/
noncomputable def right (i : Row) (m d : ℝ) : M₂ :=
  match i with
  | .p0_0 => !![(1/2)*m, 0; 0, (1/2)*d]
  | .p1_0 => !![(4/3)*m, 0; 0, (2/3)*d]
  | .p2_0 => !![(√2/2)*m, (√2/2)*m; (-√2/2)*d, (√2/2)*d]
  | .p2_1 => !![(4/3)*m, 0; 0, (4/3)*d]
  | .p3_1 => !![(1/2 + √5/10)*m + (-1/2 + √5/10)*d, (√5/5)*m + (√5/5)*d; (√5/5)*m + (√5/5)*d, (1/2 - √5/10)*m + (-1/2 - √5/10)*d]
  | .p4_0 => !![(1/2)*m + (1/2)*d, (1/2)*m + (-1/2)*d; (1/2)*m + (-1/2)*d, (1/2)*m + (1/2)*d]
  | .p4_2 => !![(√2/2)*m, (√2/2)*d; (√2/2)*m, (-√2/2)*d]
  | .p5_0 => !![(√5/5)*m, (-3/5*√5)*d; (√5/5)*m, (2/5*√5)*d]
  | .p6_1 => !![(√2/4)*m + (√2/4)*d, (1/2 - √2/4)*m + (-1/2 - √2/4)*d; (1/2)*m + (-1/2)*d, (-1/2 + √2/2)*m + (1/2 + √2/2)*d]
  | .p6_2 => !![(√2/4 + √10/20)*m + (-√2/4 + √10/20)*d, (√10/10)*m + (√10/10)*d; (√10/10)*m + (√10/10)*d, (√2/4 - √10/20)*m + (-√2/4 - √10/20)*d]
  | .p7_1 => !![(3/38 + 27/190*√5)*m + (3/38 - 27/190*√5)*d, (6/19 - 3/95*√5)*m + (6/19 + 3/95*√5)*d; (6/19 - 3/95*√5)*m + (6/19 + 3/95*√5)*d, (-9/38 + 33/190*√5)*m + (-9/38 - 33/190*√5)*d]
  | .p8_0 => !![(√2/4)*m + (-3/4*√2)*d, (√2/4)*m + (3/4*√2)*d; (√2/4)*m + (3/4*√2)*d, (√2/4)*m + (-3/4*√2)*d]
  | .p8_4 => !![(1/2)*m, (1/2)*d; (1/2)*m, (-1/2)*d]
  | .p10_0 => !![(3/25*√10)*m + (-9/100*√10)*d, (3/25*√10)*m + (9/100*√10)*d; (9/50*√10)*m + (6/25*√10)*d, (9/50*√10)*m + (-6/25*√10)*d]

/-- The corresponding major site coordinate in the radical basis. -/
noncomputable def majorValue (i : Row) : ℝ :=
  match i with
  | .p0_0 => 0
  | .p1_0 => 1
  | .p2_0 => √2
  | .p2_1 => 1
  | .p3_1 => 1/2 + √5/2
  | .p4_0 => 2
  | .p4_2 => √2
  | .p5_0 => √5
  | .p6_1 => 1 + √2
  | .p6_2 => √2/2 + √10/2
  | .p7_1 => 3/2 + √5/2
  | .p8_0 => 2*√2
  | .p8_4 => 2
  | .p10_0 => √10

/-- The corresponding minor site coordinate in the radical basis. -/
noncomputable def minorValue (i : Row) : ℝ :=
  match i with
  | .p0_0 => 0
  | .p1_0 => 0
  | .p2_0 => 0
  | .p2_1 => 1
  | .p3_1 => -1/2 + √5/2
  | .p4_0 => 0
  | .p4_2 => √2
  | .p5_0 => 0
  | .p6_1 => -1 + √2
  | .p6_2 => -√2/2 + √10/2
  | .p7_1 => 3/2 - √5/2
  | .p8_0 => 0
  | .p8_4 => 2
  | .p10_0 => 0


private theorem sqrt_eight : √8 = 2 * √2 := by
  rw [show (8 : ℝ) = 4 * 2 by norm_num, Real.sqrt_mul (by norm_num)]
  norm_num

theorem coordinates (i : Row) :
    siteMajor (profile i) = majorValue i ∧ siteMinor (profile i) = minorValue i := by
  cases i <;> constructor <;>
    norm_num [profile, siteMajor, siteMinor, majorValue, minorValue, sqrt_eight] <;> ring

theorem symbol_profile (i : Row) : HasProfile (symbol i) (profile i) := by
  cases i <;> constructor <;> norm_num [symbol, profile, energy_entries, Matrix.det_fin_two]

theorem coordinates_energy (i : Row) :
    majorValue i ^ 2 + minorValue i ^ 2 = ((profile i).1 : ℝ) := by
  obtain ⟨_, _, h, _⟩ := hasSpectrum (symbol i)
  obtain ⟨hl, hv⟩ := (symbol_profile i).spectrum
  rw [hl, hv, (coordinates i).1, (coordinates i).2, (symbol_profile i).1] at h
  exact h

/-- A closed-cell comparison written as the affine half-space normal of Appendix A. -/
theorem cell_halfspace {m d : ℝ} {i : Row} (hc : OnReducedCell m d (profile i)) (j : Row) :
    0 ≤ 2*(majorValue i - majorValue j)*m + 2*(minorValue i - minorValue j)*d +
      ((profile j).1 : ℝ) - (profile i).1 := by
  have hj : profile j ∈ reducedProfiles := by cases j <;> decide
  have h := hc.2 _ hj
  unfold siteLoss at h
  rw [(coordinates i).1, (coordinates i).2, (coordinates j).1, (coordinates j).2] at h
  linarith only [h, coordinates_energy i, coordinates_energy j]

theorem exact_product (i : Row) (m d : ℝ) :
    left i * right i m d = target i m d := by
  cases i <;> ext a b <;> fin_cases a <;> fin_cases b <;>
    norm_num [left, right, target, Matrix.mul_apply, Fin.sum_univ_two] <;> ring

theorem rounded_product (i : Row) :
    roundMatrix (left i) * rightCode i = symbol i := by
  cases i <;> ext a b <;> fin_cases a <;> fin_cases b <;>
    norm_num [left, rightCode, symbol, Matrix.mul_apply, Fin.sum_univ_two, ternary]

end GaugeFloors.Atlas

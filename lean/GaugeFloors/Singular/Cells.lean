module

public import GaugeFloors.Atlas
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum.RealSqrt

/-! Along the rank-one axis only the rank-one radii can minimize. The two
neighboring rank-one comparisons are the affine Voronoi inequalities of Appendix B. -/

@[expose] public section

namespace GaugeFloors.Singular

open Atlas Real

private theorem scaled_sqrt_bounds {m : ℝ} (hm : 0 ≤ m) :
    1414/1000*m ≤ √2*m ∧ √2*m ≤ 1415/1000*m ∧
    2236/1000*m ≤ √5*m ∧ √5*m ≤ 2237/1000*m ∧
    3162/1000*m ≤ √10*m ∧ √10*m ≤ 3163/1000*m := by
  refine ⟨?_,?_,?_,?_,?_,?_⟩ <;> apply mul_le_mul_of_nonneg_right _ hm
  all_goals first | exact Real.le_sqrt_of_sq_le (by norm_num)
                  | exact (Real.sqrt_le_left (by norm_num)).mpr (by norm_num)

/-- Each full-rank row loses strictly to a neighboring rank-one site on
the entire nonnegative horizontal axis. -/
theorem reduced_cell_rank_one {m : ℝ} (hm : 0 ≤ m) {i : Row}
    (hc : OnReducedCell m 0 (profile i)) : (profile i).2 = 0 := by
  obtain ⟨s₂,t₂,s₅,t₅,s₁₀,t₁₀⟩ := scaled_sqrt_bounds hm
  have compare (j : Row) := cell_halfspace hc j
  cases i <;> try rfl
  case p2_1 =>
    have h := compare .p1_0
    norm_num [majorValue, minorValue, profile] at h
  case p3_1 =>
    have a := compare .p2_0
    have b := compare .p4_0
    norm_num [majorValue, minorValue, profile] at a b
    linarith only [a,b,s₂,t₅]
  case p4_2 =>
    have h := compare .p2_0
    norm_num [majorValue, minorValue, profile] at h
  case p6_1 =>
    have a := compare .p5_0
    have b := compare .p8_0
    norm_num [majorValue, minorValue, profile] at a b
    linarith only [a,b,s₂,t₂,s₅]
  case p6_2 =>
    have a := compare .p5_0
    have b := compare .p8_0
    norm_num [majorValue, minorValue, profile] at a b
    linarith only [a,b,s₂,t₂,s₅,t₁₀]
  case p7_1 =>
    have a := compare .p5_0
    have b := compare .p8_0
    norm_num [majorValue, minorValue, profile] at a b
    linarith only [a,b,s₂,s₅,t₅]
  case p8_4 =>
    have h := compare .p4_0
    norm_num [majorValue, minorValue, profile] at h

/-- The six positive, nonmaximum rank-one rows have strict room for the
nonzero endpoint entries of the rank-one factor charts. -/
theorem rank_one_rounding_thresholds {m : ℝ} (hm : 0 ≤ m) {i : Row}
    (hc : OnReducedCell m 0 (profile i)) :
    match i with
    | .p1_0 => 1/2 < √m
    | .p2_0 => 1/2 < √2/2*m
    | .p4_0 => 1/2 < m/2
    | .p5_0 => 1/2 < (3/20)*√5*m
    | .p8_0 => 1/2 < √2/4*m
    | .p10_0 => 1/2 < (3/40)*√10*m
    | _ => True := by
  obtain ⟨s₂,t₂,s₅,t₅,s₁₀,t₁₀⟩ := scaled_sqrt_bounds hm
  have compare (j : Row) := cell_halfspace hc j
  cases i <;> try trivial
  case p1_0 =>
    have h := compare .p0_0
    norm_num [majorValue, minorValue, profile] at h
    apply Real.lt_sqrt_of_sq_lt
    linarith only [h]
  case p2_0 =>
    have h := compare .p1_0
    norm_num [majorValue, minorValue, profile] at h
    linarith only [h,s₂,t₂]
  case p4_0 =>
    have h := compare .p1_0
    norm_num [majorValue, minorValue, profile] at h
    linarith only [h]
  case p5_0 =>
    have h := compare .p4_0
    norm_num [majorValue, minorValue, profile] at h
    linarith only [h,s₅,t₅]
  case p8_0 =>
    have h := compare .p4_0
    norm_num [majorValue, minorValue, profile] at h
    linarith only [h,s₂,t₂]
  case p10_0 =>
    have h := compare .p4_0
    norm_num [majorValue, minorValue, profile] at h
    linarith only [h,s₁₀,t₁₀]

end GaugeFloors.Singular

module

public import ProbeLimits.Exchange.Numerators
public import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-! Transfer the exact score ordering and centered integer sums to Euclidean gradients. -/

@[expose] public section

noncomputable section

namespace ProbeLimits.Exchange

open Finset
open scoped InnerProductSpace

abbrev Space := EuclideanSpace ℝ (Fin 5)

def realVec (v : Vec) : Space := WithLp.toLp 2 (fun j ↦ (v j : ℝ))

theorem inner_realVec (v w : Vec) : ⟪realVec v, realVec w⟫_ℝ = (dot v w : ℝ) := by
  simp [realVec, EuclideanSpace.inner_toLp_toLp, dotProduct, dot, mul_comm]

theorem norm_sq_realVec (v : Vec) : ‖realVec v‖ ^ 2 = (dot v v : ℝ) := by
  rw [← real_inner_self_eq_norm_sq, inner_realVec]

def cosine (a b : Space) : ℝ := ⟪a, b⟫_ℝ / (‖a‖ * ‖b‖)

def decoded (v : Vec) : Space := (1 / 1024 : ℝ) • realVec v

theorem cosine_decoded (q v : Vec) :
    cosine (decoded q) (decoded v) = cosine (realVec q) (realVec v) := by
  let c : ℝ := 1 / 1024
  have hc : 0 < c := by norm_num [c]
  change cosine (c • realVec q) (c • realVec v) = _
  rw [cosine, cosine, real_inner_smul_left, real_inner_smul_right, norm_smul, norm_smul,
    Real.norm_eq_abs, abs_of_pos hc, ← mul_assoc, show c * ‖realVec q‖ * (c * ‖realVec v‖) =
      c * c * (‖realVec q‖ * ‖realVec v‖) by ring]
  exact mul_div_mul_left _ _ (mul_ne_zero hc.ne' hc.ne')

theorem cosine_sq (q v : Vec) :
    cosine (realVec q) (realVec v) ^ 2 = (score q v : ℝ) / (dot q q : ℝ) := by
  simp [cosine, inner_realVec, score, div_pow, mul_pow, norm_sq_realVec, div_div, mul_comm]

private theorem cosine_lt_of_score_lt {q v w : Vec} (hq : 0 < dot q q)
    (hv : 0 < dot q v) (hw : 0 < dot q w) (hscore : score q v < score q w) :
    cosine (realVec q) (realVec v) < cosine (realVec q) (realVec w) := by
  have hnonneg (u : Vec) (hu : 0 < dot q u) : 0 ≤ cosine (realVec q) (realVec u) := by
    rw [cosine, inner_realVec]
    exact div_nonneg (by exact_mod_cast hu.le) (mul_nonneg (norm_nonneg _) (norm_nonneg _))
  apply (sq_lt_sq₀ (hnonneg v hv) (hnonneg w hw)).mp
  rw [cosine_sq, cosine_sq]
  exact div_lt_div_of_pos_right (by exact_mod_cast hscore) (by exact_mod_cast hq)

theorem head_cosine_order :
    StrictAnti fun r ↦ cosine (decoded (head query)) (decoded (head (row true (headId r)))) := by
  intro a b h
  simp only [cosine_decoded]
  exact cosine_lt_of_score_lt (by decide +kernel) (positive_dots _).1 (positive_dots _).1 (head_strict h)

theorem full_cosine_order (plus : Bool) :
    StrictAnti fun r ↦ cosine (decoded query) (decoded (row plus (fullId plus r))) := by
  have pos (i : Id) : 0 < dot query (row plus i) := by
    cases plus
    · exact (positive_dots i).2.2
    · exact (positive_dots i).2.1
  intro a b h
  simp only [cosine_decoded]
  exact cosine_lt_of_score_lt (by decide +kernel) (pos _) (pos _) (full_strict plus h)

/-- Undo the coordinate scale and subtract one quarter of the actual 64-row pool sum. -/
def direction (plus : Bool) (order : Fin 64 → Id) : Space :=
  (1 / 1024 : ℝ) • ((∑ i ∈ top order, realVec (row plus i)) -
    (1 / 4 : ℝ) • ∑ i, realVec (row plus i))

theorem direction_eq_decoded (plus : Bool) (order : Fin 64 → Id) :
    direction plus order = (∑ i ∈ top order, decoded (row plus i)) -
      (1 / 4 : ℝ) • ∑ i, decoded (row plus i) := by
  simp only [direction, decoded, smul_sub, ← smul_sum, smul_smul]
  rw [mul_comm (1 / 1024 : ℝ) (1 / 4)]

private theorem sum_coord {α : Type*} (s : Finset α) (f : α → Space) (j : Fin 5) :
    (∑ i ∈ s, f i) j = ∑ i ∈ s, f i j := by
  change (PiLp.projₗ (𝕜 := ℝ) 2 (fun _ : Fin 5 ↦ ℝ) j) (∑ i ∈ s, f i) = _
  rw [map_sum]
  rfl

theorem direction_coord (plus : Bool) (order : Fin 64 → Id) (j : Fin 5) :
    direction plus order j = (centeredNum plus order j : ℝ) / 4096 := by
  simp only [direction, PiLp.smul_apply, PiLp.sub_apply, smul_eq_mul, sum_coord,
    realVec, centeredNum, Int.cast_sub, Int.cast_mul, Int.cast_sum, Int.cast_ofNat]
  ring

theorem opposite_direction :
    direction false headId = (-3 : ℝ) • direction false (fullId false) := by
  apply PiLp.ext
  intro j
  rw [PiLp.smul_apply, smul_eq_mul, direction_coord, direction_coord, centered_coordinates.1 j]
  push_cast
  ring

private theorem fourth_coordinates_nonzero : direction true headId ≠ 0 ∧
    direction false (fullId false) ≠ 0 := by
  constructor <;> intro h
  · have h₃ := congrArg (fun v : Space ↦ v (3 : Fin 5)) h
    rw [direction_coord, centered_coordinates.2.2, PiLp.zero_apply] at h₃
    norm_num at h₃
  · have h₃ := congrArg (fun v : Space ↦ v (3 : Fin 5)) h
    rw [direction_coord, centered_coordinates.2.1, PiLp.zero_apply] at h₃
    norm_num at h₃

theorem defined_directions (plus : Bool) : direction plus headId ≠ 0 ∧ direction plus (fullId plus) ≠ 0 := by
  obtain ⟨hp, hm⟩ := fourth_coordinates_nonzero
  cases plus
  · exact ⟨opposite_direction ▸ smul_ne_zero (by norm_num) hm, hm⟩
  · exact ⟨hp, hp⟩

/-- Both directions are defined on each panel. At the positive setting the top sets coincide.
At the negative setting a single adjacent exchange changes the centered cosine to minus one. -/
theorem exchange_cosines :
    cosine (direction true headId) (direction true (fullId true)) = 1 ∧
    cosine (direction false headId) (direction false (fullId false)) = -1 := by
  obtain ⟨hplus, hminus⟩ := fourth_coordinates_nonzero
  constructor
  · change cosine (direction true headId) (direction true headId) = 1
    rw [cosine, real_inner_self_eq_norm_sq, pow_two, div_self (mul_ne_zero
      (norm_ne_zero_iff.mpr hplus) (norm_ne_zero_iff.mpr hplus))]
  · rw [opposite_direction, cosine, real_inner_smul_left, norm_smul, Real.norm_eq_abs,
      real_inner_self_eq_norm_sq]
    norm_num
    field_simp [norm_ne_zero_iff.mpr hminus]

end ProbeLimits.Exchange

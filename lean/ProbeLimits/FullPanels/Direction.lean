module

public import ProbeLimits.FullPanels.Centering
public import ProbeLimits.Direction

/-! A single exchange in any member of the classifier family separates the two
defined, pool-centered Euclidean updates. The two estimates below use their actual
readout coordinates and the two orthogonal signed axes in the full gradients. -/

@[expose] public section

noncomputable section

namespace ProbeLimits.FullPanels

open Finset Neighbors
open scoped InnerProductSpace

set_option maxRecDepth 2048

def panel (tau : Id → ℝ) : Oracle Space := fun i ↦ row i (tau i)
def InRange (tau : Id → ℝ) : Prop := ∀ i, 0 < tau i ∧ tau i < 2 * radius / 3
def remainderUpdate (tau : Id → ℝ) (T : Finset Id) : Space :=
  center T (fun i ↦ offAxes i (tau i))

theorem update_split (tau : Id → ℝ) (T : Finset Id) :
    center T (panel tau) = center T onAxes + remainderUpdate tau T := by
  simp [center, remainderUpdate, offAxes, panel, smul_sub, sum_sub_distrib]

theorem center_orthogonal (tau : Id → ℝ) (T U : Finset Id) :
    ⟪center T onAxes, remainderUpdate tau U⟫_ℝ = 0 := by
  simp only [center, remainderUpdate, sum_inner, inner_sum, real_inner_smul_left,
    real_inner_smul_right, axes_orthogonal, mul_zero, sum_const_zero]

theorem component_norms (tau : Id → ℝ) (T : Finset Id) :
    ‖center T onAxes‖ ≤ ‖center T (panel tau)‖ ∧
    ‖remainderUpdate tau T‖ ≤ ‖center T (panel tau)‖ := by
  have h := norm_add_sq_real (center T onAxes) (remainderUpdate tau T)
  rw [← update_split, center_orthogonal] at h
  constructor <;> apply (sq_le_sq₀ (norm_nonneg _) (norm_nonneg _)).mp
  · linarith only [h, sq_nonneg ‖remainderUpdate tau T‖]
  · linarith only [h, sq_nonneg ‖center T onAxes‖]

theorem head_update_norm (tau : Id → ℝ) : 9/100 < ‖center insiders (panel tau)‖ := by
  have hi (i : Fin 16) : delta ≤ visible (.inl i) := by
    simp [visible, number]
    positivity
  have ho (o : Fin 48) : visible (.inr o) ≤ 64 / 2097152 := by
    have h : (o.val : ℝ) ≤ 47 := by exact_mod_cast (show o.val ≤ 47 by omega)
    simp [visible, number]
    linarith
  have left : (16 : ℝ) * (3/4 * delta) ≤ ∑ i : Fin 16, (3/4 : ℝ)*visible (.inl i) := by
    simpa using (sum_le_sum (s := (univ : Finset (Fin 16))) (fun i _ ↦
      mul_le_mul_of_nonneg_left (hi i) (by norm_num : (0 : ℝ) ≤ 3/4)))
  have right : (48 : ℝ) * (-(1/4) * (64/2097152)) ≤
      ∑ o : Fin 48, (-(1/4) : ℝ)*visible (.inr o) := by
    simpa using (sum_le_sum (s := (univ : Finset (Fin 48))) (fun o _ ↦
      mul_le_mul_of_nonpos_left (ho o) (by norm_num : (-(1/4) : ℝ) ≤ 0)))
  have c : center insiders (panel tau) (.inl 1) =
      (∑ i : Fin 16, (3/4 : ℝ)*visible (.inl i)) +
        ∑ o : Fin 48, (-(1/4) : ℝ)*visible (.inr o) := by
    rw [coordinate_center, Fintype.sum_sum_type]
    norm_num [coefficient, insiders, headSet, panel, row, pack, headRow]
  have hc : 9/100 < center insiders (panel tau) (.inl 1) := by
    rw [c]
    linarith only [left, right, show delta = 1/128 by rfl]
  exact hc.trans_le ((le_abs_self _).trans (PiLp.norm_apply_le (center insiders (panel tau)) (.inl 1)))

/-- The private derivative coordinate at (i,last) survives centering for every set. -/
theorem update_defined (tau : Id → ℝ) (T : Finset Id) : center T (panel tau) ≠ 0 := by
  let k : Id := .inl 0
  let c : Coord := .inr (.inr (k, lastHidden))
  have hcoord : center T (panel tau) c = coefficient T k * ell := by
    rw [coordinate_center]
    simp [c, panel, row, pack, matrixRow, theta, mul_ite]
  intro zero
  have hc : center T (panel tau) c = 0 := by simp [zero]
  rw [hcoord] at hc
  by_cases h : k ∈ T <;> norm_num [coefficient, h, ell] at hc

theorem exchanged_axis_norm (i : Fin 16) (o : Fin 48) :
    7/5 < ‖center (exchanged i o) onAxes‖ := by
  let T := exchanged i o
  have gap := axis_error T (exchanged_card i o)
  have triangle := norm_sub_norm_le (center T ideal) (center T onAxes)
  rw [norm_sub_rev] at triangle
  have big : 1413/1000 < ‖center T ideal‖ := by
    nlinarith only [ideal_exchange_sq i o, norm_nonneg (center T ideal)]
  linarith

private theorem cosine_components (tau : Id → ℝ) (S F : Finset Id) :
    |⟪center S (panel tau), center F (panel tau)⟫_ℝ| ≤
      ‖center S onAxes‖ * ‖center F (panel tau)‖ +
      ‖center S (panel tau)‖ * ‖remainderUpdate tau F‖ := by
  have h : ⟪center S (panel tau), center F (panel tau)⟫_ℝ =
      ⟪center S onAxes, center F onAxes⟫_ℝ +
        ⟪remainderUpdate tau S, remainderUpdate tau F⟫_ℝ := by
    rw [update_split tau S, update_split tau F, inner_add_left, inner_add_right, inner_add_right,
      center_orthogonal, real_inner_comm (center F onAxes) (remainderUpdate tau S), center_orthogonal]
    ring
  rw [h]
  refine (abs_add_le _ _).trans (add_le_add ?_ ?_)
  · exact (abs_real_inner_le_norm _ _).trans (mul_le_mul_of_nonneg_left
      (component_norms tau F).1 (norm_nonneg _))
  · exact (abs_real_inner_le_norm _ _).trans (mul_le_mul_of_nonneg_right
      (component_norms tau S).2 (norm_nonneg _))

/-- Any outsider replacing any one insider gives a defined cosine of absolute value
strictly below four fifths, for arbitrary assignments of all 64 score levels. -/
theorem one_exchange (tau : Id → ℝ) (ht : InRange tau) (i : Fin 16) (o : Fin 48) :
    let S := insiders
    let F := exchanged i o
    center S (panel tau) ≠ 0 ∧ center F (panel tau) ≠ 0 ∧
      |cosine (center S (panel tau)) (center F (panel tau))| < 4/5 := by
  let F := exchanged i o
  let x := center insiders (panel tau)
  let y := center F (panel tau)
  have xs : 9/100 < ‖x‖ := head_update_norm tau
  have yf : 7/5 < ‖y‖ := (exchanged_axis_norm i o).trans_le (component_norms tau F).1
  have sa : ‖center insiders onAxes‖ ≤ 24/2000 := by
    simpa [balanced] using axis_error insiders insiders_card
  have fb : ‖remainderUpdate tau F‖ ≤ 24 * (1/32) :=
    center_norm_le F (exchanged_card i o) _ _ fun k ↦ off_axes_norm k (ht k)
  have sa' : ‖center insiders onAxes‖ ≤ 2/15 * ‖x‖ := by linarith
  have fb' : ‖remainderUpdate tau F‖ ≤ 15/28 * ‖y‖ := by linarith
  have pos : 0 < ‖x‖ * ‖y‖ := mul_pos (by linarith) (by linarith)
  refine ⟨update_defined tau _, update_defined tau _, ?_⟩
  change |⟪x,y⟫_ℝ / (‖x‖ * ‖y‖)| < _
  rw [abs_div, abs_of_pos pos, div_lt_iff₀ pos]
  calc
    _ ≤ _ := cosine_components tau insiders F
    _ ≤ (2/15 * ‖x‖) * ‖y‖ + ‖x‖ * (15/28 * ‖y‖) := add_le_add
        (mul_le_mul_of_nonneg_right sa' (norm_nonneg _)) (mul_le_mul_of_nonneg_left fb' (norm_nonneg _))
    _ < _ := by nlinarith only [pos]

end ProbeLimits.FullPanels

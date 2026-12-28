module

public import ProbeLimits.FullPanels.Rows

/-! Centering, balanced signed axes, and the effect of replacing one member.
All sums are over the same 64 candidate IDs. -/

@[expose] public section

noncomputable section

namespace ProbeLimits.FullPanels

set_option maxRecDepth 2048

open Finset Neighbors
open scoped InnerProductSpace

abbrev insiders := headSet 16 48

def coefficient (T : Finset Id) (i : Id) : ℝ := (if i ∈ T then 1 else 0) - 1/4

def center {E : Type*} [AddCommMonoid E] [Module ℝ E] (T : Finset Id) (rows : Id → E) : E :=
  ∑ i, coefficient T i • rows i

theorem center_eq {E : Type*} [AddCommGroup E] [Module ℝ E] (T : Finset Id) (rows : Id → E) :
    center T rows = (∑ i ∈ T, rows i) - (1/4 : ℝ) • ∑ i, rows i := by
  simp [center, coefficient, sub_smul, ite_smul, sum_sub_distrib, smul_sum]

theorem coordinate_center (T : Finset Id) (g : Id → Space) (j : Coord) :
    center T g j = ∑ i, coefficient T i * g i j := by
  change (PiLp.projₗ (𝕜 := ℝ) 2 (fun _ : Coord ↦ ℝ) j) (∑ i, coefficient T i • g i) = _
  rw [map_sum]
  rfl

theorem weight_sum (T : Finset Id) (h : T.card = 16) : ∑ i, |coefficient T i| = 24 := by
  classical
  have w (i : Id) : |coefficient T i| = if i ∈ T then 3/4 else 1/4 := by
    by_cases hi : i ∈ T <;> norm_num [coefficient, hi]
  simp_rw [w]
  have split := sum_add_sum_compl T (fun i ↦ if i ∈ T then (3/4 : ℝ) else 1/4)
  rw [← split]
  have hc : Tᶜ.card = 48 := by simp [card_compl, h]
  have left : (∑ i ∈ T, if i ∈ T then (3/4 : ℝ) else 1/4) = ∑ _i ∈ T, (3/4 : ℝ) :=
    sum_congr rfl fun _ hi ↦ ite_eq_left hi
  have right : (∑ i ∈ Tᶜ, if i ∈ T then (3/4 : ℝ) else 1/4) = ∑ _i ∈ Tᶜ, (1/4 : ℝ) :=
    sum_congr rfl fun _ hi ↦ ite_eq_right (mem_compl.mp hi)
  rw [left, right]
  norm_num [h, hc]

/-- The triangle inequality uses the actual centered weights for a top-16 set. -/
theorem center_norm_le (T : Finset Id) (h : T.card = 16) (g : Id → Space) (r : ℝ)
    (bound : ∀ i, ‖g i‖ ≤ r) : ‖center T g‖ ≤ 24 * r := by
  calc
    _ ≤ ∑ i, ‖coefficient T i • g i‖ := norm_sum_le _ _
    _ ≤ ∑ i, |coefficient T i| * r := by
      apply sum_le_sum
      intro i _
      rw [norm_smul, Real.norm_eq_abs]
      exact mul_le_mul_of_nonneg_left (bound i) (abs_nonneg _)
    _ = _ := by rw [← sum_mul, weight_sum T h]

theorem insiders_card : insiders.card = 16 := by simp [insiders, headSet]

def exchanged (i : Fin 16) (o : Fin 48) : Finset Id := insert (.inr o) (insiders.erase (.inl i))

theorem exchanged_card (i : Fin 16) (o : Fin 48) : (exchanged i o).card = 16 := by
  have hi : (Sum.inl i : Id) ∈ insiders := by simp [insiders, headSet]
  have ho : (Sum.inr o : Id) ∉ insiders.erase (.inl i) := by simp [insiders, headSet]
  rw [exchanged, card_insert_of_notMem ho, card_erase_of_mem hi, insiders_card]

theorem center_exchange {E : Type*} [AddCommGroup E] [Module ℝ E] (g : Id → E)
    (i : Fin 16) (o : Fin 48) :
    center (exchanged i o) g = center insiders g + g (.inr o) - g (.inl i) := by
  have hi : (Sum.inl i : Id) ∈ insiders := by simp [insiders, headSet]
  have ho : (Sum.inr o : Id) ∉ insiders.erase (.inl i) := by simp [insiders, headSet]
  rw [center_eq, center_eq, exchanged, sum_insert ho, sum_erase_eq_sub hi]
  abel

def unitAxis (j : Fin 2) : Space := by classical exact EuclideanSpace.single (axisCoord j) 1
def ideal (i : Id) : Space := sign i • unitAxis (axis i)
def onAxes (i : Id) : Space := height i • ideal i
def offAxes (i : Id) (tau : ℝ) : Space := row i tau - onAxes i

theorem ideal_norm (i : Id) : ‖ideal i‖ = 1 := by
  simp [ideal, unitAxis, PiLp.norm_single, norm_smul, Real.norm_eq_abs, sign_abs]

theorem balanced : center insiders ideal = 0 := by
  have hI : ∑ i, signI i = 0 := by decide +kernel
  have hO : ∑ o, signO o = 0 := by decide +kernel
  have hI' : ∑ i, (signI i : ℝ) = 0 := by exact_mod_cast hI
  have hO' : ∑ o, (signO o : ℝ) = 0 := by exact_mod_cast hO
  simp [center, coefficient, insiders, headSet, ideal, axis, sign, Fintype.sum_sum_type,
    ← smul_sum, ← sum_smul, hI', hO']

theorem ideal_exchange_sq (i : Fin 16) (o : Fin 48) :
    ‖center (exchanged i o) ideal‖ ^ 2 = 2 := by
  have cross : ⟪ideal (.inr o), ideal (.inl i)⟫_ℝ = 0 := by
    simp [ideal, unitAxis, axis, axisCoord, axisHidden, real_inner_smul_left, real_inner_smul_right,
      EuclideanSpace.inner_single_left]
  rw [center_exchange, balanced, zero_add, norm_sub_sq_real, cross, ideal_norm, ideal_norm]
  norm_num

theorem axis_error (T : Finset Id) (hT : T.card = 16) :
    ‖center T onAxes - center T ideal‖ ≤ 24 / 2000 := by
  have change : center T onAxes - center T ideal = center T (fun i ↦ onAxes i - ideal i) := by
    simp [center, smul_sub, sum_sub_distrib]
  rw [change]
  rw [show (24/2000 : ℝ) = 24*(1/2000) by ring]
  apply center_norm_le T hT
  intro i
  rw [show onAxes i - ideal i = (height i - 1) • ideal i by simp [onAxes, sub_smul],
    norm_smul, Real.norm_eq_abs, ideal_norm, mul_one,
    abs_of_nonpos (by linarith [(height_range i).2])]
  linarith [(height_range i).1]

theorem off_axes_coord (i : Id) (tau : ℝ) (j : Fin 2) :
    offAxes i tau (axisCoord j) = 0 := by
  change hiddenRow i tau (axisHidden j) - height i * (sign i * (unitAxis (axis i) (axisCoord j))) = 0
  by_cases e : j = axis i <;> simp [hiddenRow, axisHidden, axisCoord, unitAxis, PiLp.single_apply, e]

theorem axes_orthogonal (i k : Id) (tau : ℝ) : ⟪onAxes i, offAxes k tau⟫_ℝ = 0 := by
  simp [onAxes, ideal, unitAxis, real_inner_smul_left, EuclideanSpace.inner_single_left, off_axes_coord]

theorem off_axes_norm (i : Id) {tau : ℝ} (ht : 0 < tau ∧ tau < 2 * radius / 3) :
    ‖offAxes i tau‖ ≤ 1/32 := by
  have hs := norm_add_sq_real (onAxes i) (offAxes i tau)
  rw [axes_orthogonal, show onAxes i + offAxes i tau = row i tau by simp [offAxes],
    row_unit i ht] at hs
  have h0 : 0 ≤ height i := Real.sqrt_nonneg _
  rw [onAxes, norm_smul, Real.norm_eq_abs, abs_of_nonneg h0, ideal_norm, mul_one, height_sq] at hs
  nlinarith only [hs, (remainder_range i).2, norm_nonneg (offAxes i tau)]

end ProbeLimits.FullPanels

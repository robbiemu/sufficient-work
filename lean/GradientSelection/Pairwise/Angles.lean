module

public import GradientSelection.Pairwise.Support

/-!
# Raw and normalized data for the same support

The normalized cosine is extended by zero when a norm vanishes. Its value there
does not affect the correction, since the corresponding magnitude is also zero.
-/

@[expose] public section

noncomputable section

namespace GradientSelection.Pairwise

open scoped InnerProductSpace

variable {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]

def normalizedDot (x y : V) : ℝ := ⟪x, y⟫_ℝ / (‖x‖ * ‖y‖)

/-- The correction written in terms of the two magnitudes, latent dot cosine,
and pullback dot cosine, in that order. -/
def angularSupport (f g ρ η : ℝ) : ℝ :=
  √(f ^ 2 + g ^ 2 - 2*f*g*(ρ*η - √((1 - ρ ^ 2)*(1 - η ^ 2))))

theorem normalizedDot_sq_le_one (x y : V) : normalizedDot x y ^ 2 ≤ 1 := by
  obtain ⟨hl, hu⟩ := abs_le.mp (abs_real_inner_div_norm_mul_norm_le_one x y)
  simpa [normalizedDot] using sq_le_sq' hl hu

theorem inner_eq_normalizedDot (x y : V) : ⟪x, y⟫_ℝ = (‖x‖ * ‖y‖) * normalizedDot x y := by
  by_cases hx : x = 0
  · simp [hx]
  by_cases hy : y = 0
  · simp [hy]
  unfold normalizedDot
  field_simp

theorem gramArea_eq_normalizedDot (x y : V) :
    gramArea x y = (‖x‖ * ‖y‖) * √(1 - normalizedDot x y ^ 2) := by
  unfold gramArea
  rw [inner_eq_normalizedDot x y,
    show ‖x‖ ^ 2 * ‖y‖ ^ 2 - (‖x‖ * ‖y‖ * normalizedDot x y) ^ 2 =
      (‖x‖ * ‖y‖) ^ 2 * (1 - normalizedDot x y ^ 2) by ring,
    Real.sqrt_mul (sq_nonneg _), Real.sqrt_sq (by positivity)]

theorem gramArea_nonneg_smul (x y : V) {a b : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b) :
    gramArea (a • x) (b • y) = a*b*gramArea x y := by
  unfold gramArea
  rw [norm_smul_sq, norm_smul_sq, real_inner_smul_left, real_inner_smul_right,
    show a ^ 2 * ‖x‖ ^ 2 * (b ^ 2 * ‖y‖ ^ 2) - (a * (b * ⟪x, y⟫_ℝ)) ^ 2 =
      (a*b) ^ 2 * (‖x‖ ^ 2 * ‖y‖ ^ 2 - ⟪x, y⟫_ℝ ^ 2) by ring,
    Real.sqrt_mul (sq_nonneg _), Real.sqrt_sq (mul_nonneg ha hb)]

/-- Conversion for arbitrary fixed nonnegative source weights. In the cosine gap
they are the reciprocals of the two observed full gradient norms. -/
theorem rawSupport_eq_angularSupport (x y v w : V) {a b : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b) :
    rawSupport (a • x) (b • y) v w =
      angularSupport (a*‖x‖*‖v‖) (b*‖y‖*‖w‖) (normalizedDot x y) (normalizedDot v w) := by
  unfold rawSupport angularSupport
  rw [norm_smul_sq, norm_smul_sq, gramArea_nonneg_smul _ _ ha hb,
    real_inner_smul_left, real_inner_smul_right, inner_eq_normalizedDot x y,
    inner_eq_normalizedDot v w, gramArea_eq_normalizedDot, gramArea_eq_normalizedDot,
    Real.sqrt_mul (sub_nonneg.mpr (normalizedDot_sq_le_one x y))]
  congr 1
  ring

/-- The squared radical in raw-dot coordinates, including vanishing radii. -/
theorem rawSupport_sq (x y v w : V) :
    rawSupport x y v w ^ 2 = ‖x‖ ^ 2 * ‖v‖ ^ 2 + ‖y‖ ^ 2 * ‖w‖ ^ 2 -
      2 * ⟪x, y⟫_ℝ * ⟪v, w⟫_ℝ + 2 * gramArea x y * gramArea v w := by
  apply Real.sq_sqrt
  have hcross : ⟪x, y⟫_ℝ * ⟪v, w⟫_ℝ ≤ (‖x‖ * ‖y‖) * (‖v‖ * ‖w‖) := by
    calc _ ≤ |⟪x, y⟫_ℝ * ⟪v, w⟫_ℝ| := le_abs_self _
         _ = |⟪x, y⟫_ℝ| * |⟪v, w⟫_ℝ| := abs_mul _ _
         _ ≤ _ := mul_le_mul (abs_real_inner_le_norm _ _) (abs_real_inner_le_norm _ _)
                   (abs_nonneg _) (by positivity)
  nlinarith only [hcross, sq_nonneg (‖x‖ * ‖v‖ - ‖y‖ * ‖w‖),
    mul_nonneg (gramArea_nonneg x y) (gramArea_nonneg v w)]

/-- The pullback or latent length may vanish on either row. -/
theorem angularSupport_zero_left {g : ℝ} (hg : 0 ≤ g) (ρ η : ℝ) :
    angularSupport 0 g ρ η = g := by simp [angularSupport, Real.sqrt_sq hg]

theorem angularSupport_zero_right {f : ℝ} (hf : 0 ≤ f) (ρ η : ℝ) :
    angularSupport f 0 ρ η = f := by simp [angularSupport, Real.sqrt_sq hf]

/-- With independent orientations the antipodal normalized correlation gives the sum. -/
theorem angularSupport_neg_eta {f g η : ℝ} (hf : 0 ≤ f) (hg : 0 ≤ g) (hη : η ^ 2 ≤ 1) :
    angularSupport f g (-η) η = f + g := by
  unfold angularSupport
  rw [neg_sq, ← sq, Real.sqrt_sq (sub_nonneg.mpr hη)]
  conv_lhs => arg 1; equals (f + g) ^ 2 => ring
  exact Real.sqrt_sq (add_nonneg hf hg)

end GradientSelection.Pairwise

module

public import GradientSelection.Conditioned.Perspective.Block
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Homogeneous partial-Gram constraints, including the exclusion of zero scale. -/

@[expose] public section

noncomputable section

namespace GradientSelection.Conditioned

open Matrix Module
open scoped InnerProductSpace Matrix

variable {I H : Type*} [Fintype I] [LinearOrder I] [NormedAddCommGroup H] [InnerProductSpace ℝ H]

theorem posSemidef_smul_iff_of_pos {J : Type*} [Fintype J] {a : ℝ} (ha : 0 < a)
    (K : Matrix J J ℝ) : (a • K).PosSemidef ↔ K.PosSemidef := by
  constructor
  · intro h
    have h' := h.smul (inv_nonneg.mpr ha.le)
    simpa [smul_smul, inv_mul_cancel₀ ha.ne'] using h'
  · exact (·.smul ha.le)

/-- A PSD Gram with every squared length bounded by zero is zero. -/
theorem eq_zero_of_posSemidef_diag_nonpos {J : Type*} [Fintype J] (X : Matrix J J ℝ)
    (hX : X.PosSemidef) (hdiag : ∀ i, X i i ≤ 0) : X = 0 := by
  classical
  obtain ⟨z,rfl⟩ := (exists_gram_iff (W := EuclideanSpace ℝ J) X).mpr
    ⟨hX, by simpa using X.rank_le_card_width⟩
  have hz (i : J) : z i = 0 := by
    have h := hdiag i
    rw [gram_apply, real_inner_self_eq_norm_sq] at h
    exact norm_eq_zero.mp (by nlinarith [norm_nonneg (z i)])
  ext i j
  simp [gram_apply, hz]

def liftedDotObjective (D : ReadModel I H) (S F : Finset I) (a : ℝ) (X : Matrix I I ℝ) : ℝ :=
  a * ⟪centered S D.visible, centered F D.visible⟫_ℝ + centerWeight S ⬝ᵥ X *ᵥ centerWeight F

theorem lifted_dot_scale (D : ReadModel I H) (S F : Finset I) (a : ℝ) (K : Matrix I I ℝ) :
    liftedDotObjective D S F a (a • K) = a * dotObjective D S F K := by
  simp [liftedDotObjective, dotObjective, Matrix.smul_mulVec, dotProduct_smul, smul_eq_mul, mul_add]

-- 'scale' is the variable λ in the paper. The sign and tie cases remain fixed from the data.
def perspectiveCertificate (D : ReadModel I H) (O : Observations I) (F : Finset I) (k : ℕ)
    (scale : ℝ) (X : Matrix I I ℝ) : Prop :=
  0 ≤ scale ∧ X.PosSemidef ∧ (∀ i, X i i ≤ scale * (O.cap i)^2) ∧
    (∀ i j, O.mask i j → X i j = scale * O.entry i j) ∧
    F.card = k ∧ ∀ i ∈ F, ∀ j ∉ F,
      signedCut true (D.numerator i) (D.numerator j)
        (scale * ‖D.visible i‖^2 + X i i) (scale * ‖D.visible j‖^2 + X j j)

private theorem signedCut_scale {a : ℝ} (ha : 0 < a) (qi qj vi vj : ℝ) :
    signedCut true qi qj (a*vi) (a*vj) ↔ signedCut true qi qj vi vj := by
  by_cases hp : 0 < qi ∧ 0 < qj
  · simp [signedCut, hp, cutoff, mul_div_assoc, mul_le_mul_iff_of_pos_left ha]
  by_cases hn : qi < 0 ∧ qj < 0
  · simp [signedCut, hp, hn, cutoff, mul_div_assoc, mul_le_mul_iff_of_pos_left ha]
  simp [signedCut, hp, hn]

theorem perspective_certificate_scale (D : ReadModel I H) (O : Observations I)
    (F : Finset I) (k : ℕ) (hd : Fintype.card I ≤ finrank ℝ D.residual) {a : ℝ} (ha : 0 < a)
    (K : Matrix I I ℝ) :
    perspectiveCertificate D O F k a (a • K) ↔ certificate D O F k true K := by
  rw [certificate_of_large_dimension D O F k hd]
  simp only [perspectiveCertificate, ha.le, true_and, posSemidef_smul_iff_of_pos ha, fitsObservations, gramWins, Bool.true_or,
    Matrix.smul_apply, smul_eq_mul, mul_le_mul_iff_of_pos_left ha, mul_right_inj' ha.ne',
    ← mul_add, signedCut_scale ha, and_assoc]

/-- Finite diagonal caps force the lifted Gram to vanish at zero scale.
A normalized positive dot therefore has a strictly positive perspective scale. -/
theorem perspective_scale_positive (D : ReadModel I H) [FiniteDimensional ℝ D.residual]
    (O : Observations I) (S F : Finset I) (k : ℕ) (_hd : Fintype.card I ≤ finrank ℝ D.residual)
    {a : ℝ} {X : Matrix I I ℝ} (h : perspectiveCertificate D O F k a X)
    (hC : liftedDotObjective D S F a X = 1) : 0 < a := by
  by_contra! ha
  have hzero : a = 0 := le_antisymm ha h.1
  have hX := eq_zero_of_posSemidef_diag_nonpos X h.2.1 (fun i ↦ by
    simpa [hzero] using h.2.2.1 i)
  simp [liftedDotObjective, hzero, hX] at hC

end GradientSelection.Conditioned

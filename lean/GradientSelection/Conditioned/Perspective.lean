module

public import GradientSelection.Conditioned.Perspective.Scaling
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! The exact feasible values of the normalized positive-cosine semidefinite program. -/

@[expose] public section

noncomputable section

namespace GradientSelection.Conditioned

open Matrix Module Set
open scoped InnerProductSpace Matrix

variable {I H : Type*} [Fintype I] [LinearOrder I] [NormedAddCommGroup H] [InnerProductSpace ℝ H]

def reciprocalCosine (D : ReadModel I H) (S F : Finset I) (K : Matrix I I ℝ) : ℝ :=
  √(dotObjective D S S K * dotObjective D F F K) / dotObjective D S F K

def perspectiveValues (D : ReadModel I H) (O : Observations I) (S F : Finset I) (k : ℕ) : Set ℝ :=
  {u | 0 ≤ u ∧ ∃ (a : ℝ) (X : Matrix I I ℝ), perspectiveCertificate D O F k a X ∧
    liftedDotObjective D S F a X = 1 ∧
      (!![liftedDotObjective D S S a X,u;u,liftedDotObjective D F F a X] :
        Matrix (Fin 2) (Fin 2) ℝ).PosSemidef}

theorem norm_objectives_pos (D : ReadModel I H) [FiniteDimensional ℝ D.residual]
    (S F : Finset I) {K : Matrix I I ℝ} (hK : K.PosSemidef)
    (hr : K.rank ≤ finrank ℝ D.residual) (hC : 0 < dotObjective D S F K) :
    0 < dotObjective D S S K ∧ 0 < dotObjective D F F K := by
  obtain ⟨z,rfl⟩ := (exists_gram_iff (W := D.residual) K).mpr ⟨hK,hr⟩
  rw [← centered_dot] at hC
  rw [← centered_sqNorm D z S, ← centered_sqNorm D z F]
  have hs : centered S (D.gradient z) ≠ 0 := by
    intro hg
    rw [hg,inner_zero_left] at hC
    exact (lt_irrefl _ hC)
  have hf : centered F (D.gradient z) ≠ 0 := by
    intro hg
    rw [hg,inner_zero_right] at hC
    exact (lt_irrefl _ hC)
  exact ⟨pow_pos (norm_pos_iff.mpr hs) _,pow_pos (norm_pos_iff.mpr hf) _⟩

private theorem perspective_block_scaled {a A B u : ℝ} (ha : 0 < a) (hA : 0 < A)
    (hB : 0 < B) (hu : 0 ≤ u) :
    (!![a*A,u;u,a*B] : Matrix (Fin 2) (Fin 2) ℝ).PosSemidef ↔ u ≤ a*√(A*B) := by
  have hsq : (a*√(A*B))^2 = (a*A)*(a*B) := by
    rw [mul_pow, Real.sq_sqrt (mul_nonneg hA.le hB.le)]
    ring
  rw [perspective_block_iff (mul_pos ha hA), ← hsq,
    sq_le_sq₀ hu (mul_nonneg ha.le (Real.sqrt_nonneg _))]

/-- The normalized lifted program reaches exactly the entire nonnegative interval
below the reciprocal cosine of some feasible Gram. -/
theorem positive_cosine_perspective (D : ReadModel I H) [FiniteDimensional ℝ D.residual]
    (O : Observations I) (S F : Finset I) (k : ℕ) (hd : Fintype.card I ≤ finrank ℝ D.residual)
    (hC : ∀ K, certificate D O F k true K → 0 < dotObjective D S F K) (u : ℝ) :
    u ∈ perspectiveValues D O S F k ↔
      0 ≤ u ∧ ∃ K, certificate D O F k true K ∧ u ≤ reciprocalCosine D S F K := by
  constructor
  · rintro ⟨hu,a,X,hX,hN,hP⟩
    have ha := perspective_scale_positive D O S F k hd hX hN
    let K := a⁻¹ • X
    have he : a • K = X := by simp [K,smul_smul,mul_inv_cancel₀ ha.ne']
    have hK : certificate D O F k true K :=
      (perspective_certificate_scale D O F k hd ha K).mp (he.symm ▸ hX)
    obtain ⟨hA,hB⟩ := norm_objectives_pos D S F hK.1 hK.2.1 (hC K hK)
    have hc : a * dotObjective D S F K = 1 := by rw [← lifted_dot_scale,he]; exact hN
    have haC : a = (dotObjective D S F K)⁻¹ := by
      rw [← one_div]
      exact (eq_div_iff (hC K hK).ne').mpr hc
    rw [← he, lifted_dot_scale, lifted_dot_scale] at hP
    have hb := (perspective_block_scaled ha hA hB hu).mp hP
    refine ⟨hu,K,hK,?_⟩
    rw [haC, mul_comm, ← div_eq_mul_inv] at hb
    exact hb
  · rintro ⟨hu,K,hK,hU⟩
    let C := dotObjective D S F K
    have hc : 0 < C := hC K hK
    let a := C⁻¹
    have ha : 0 < a := inv_pos.mpr hc
    obtain ⟨hA,hB⟩ := norm_objectives_pos D S F hK.1 hK.2.1 hc
    refine ⟨hu,a,a • K,(perspective_certificate_scale D O F k hd ha K).mpr hK,?_,?_⟩
    · rw [lifted_dot_scale]
      exact inv_mul_cancel₀ hc.ne'
    · rw [lifted_dot_scale,lifted_dot_scale]
      apply (perspective_block_scaled ha hA hB hu).mpr
      simpa only [reciprocalCosine,div_eq_mul_inv,a,C,mul_comm] using hU

/-- The lifted program and the reciprocal cosine objective on the closed feasible
Grams have the same upper bounds. -/
theorem positive_cosine_perspective_upperBounds (D : ReadModel I H) [FiniteDimensional ℝ D.residual]
    (O : Observations I) (S F : Finset I) (k : ℕ) (hd : Fintype.card I ≤ finrank ℝ D.residual)
    (hC : ∀ K, certificate D O F k true K → 0 < dotObjective D S F K) :
    upperBounds (perspectiveValues D O S F k) =
      upperBounds (reciprocalCosine D S F '' {K | certificate D O F k true K}) := by
  ext b
  constructor
  · intro hb y
    rintro ⟨K,hK,rfl⟩
    have hK' : certificate D O F k true K := hK
    obtain ⟨hA,hB⟩ := norm_objectives_pos D S F hK'.1 hK'.2.1 (hC K hK')
    apply hb
    apply (positive_cosine_perspective D O S F k hd hC _).mpr
    exact ⟨div_nonneg (Real.sqrt_nonneg _) (hC K hK').le,K,hK',le_rfl⟩
  · intro hb y hy
    obtain ⟨_,K,hK,hyK⟩ := (positive_cosine_perspective D O S F k hd hC _).mp hy
    exact hyK.trans (hb ⟨K,hK,rfl⟩)

end GradientSelection.Conditioned

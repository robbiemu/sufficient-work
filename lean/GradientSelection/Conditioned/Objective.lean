module

public import GradientSelection.Conditioned.Model
public import GradientSelection.Cohort

/-! The actual selected mean minus the full pool mean and its partial-Gram objective. -/

@[expose] public section

noncomputable section

namespace GradientSelection.Conditioned

open scoped InnerProductSpace BigOperators Matrix
open Matrix

variable {I H : Type*} [Fintype I] [LinearOrder I] [NormedAddCommGroup H] [InnerProductSpace ℝ H]

def centerWeight (A : Finset I) (i : I) : ℝ :=
  (if i ∈ A then (A.card : ℝ)⁻¹ else 0) - (Fintype.card I : ℝ)⁻¹

def centered (A : Finset I) (g : I → H) : H :=
  (A.card : ℝ)⁻¹ • (∑ i ∈ A, g i) - (Fintype.card I : ℝ)⁻¹ • (∑ i, g i)

/-- The manuscript's two expressions for the centered update agree. -/
theorem weighted_center (A : Finset I) (g : I → H) :
    weightedMean (centerWeight A) g = centered A g := by
  classical
  simp [weightedMean, centerWeight, centered, sub_smul, ite_smul, Finset.sum_sub_distrib,
    Finset.smul_sum]

omit [LinearOrder I] in
private theorem weighted_dot (x y : I → ℝ) (g : I → H) :
    ⟪weightedMean x g, weightedMean y g⟫_ℝ = x ⬝ᵥ (gram ℝ g) *ᵥ y := by
  simpa [weightedMean] using (star_dotProduct_gram_mulVec (𝕜 := ℝ) g x y).symm

omit [Fintype I] [LinearOrder I] in
theorem gradient_gram (D : ReadModel I H) (z : I → D.residual) :
    gram ℝ (D.gradient z) = gram ℝ D.visible + gram ℝ z := by
  ext i j
  change ⟪D.visible i + (z i : H), D.visible j + (z j : H)⟫_ℝ = _
  rw [inner_add_left, inner_add_right, inner_add_right, D.visible_orthogonal,
    ← real_inner_comm (z i : H) (D.visible j), D.visible_orthogonal, add_zero, zero_add]
  rfl

/-- The variable part is the bilinear form in the residual Gram. The same formula with
equal sets gives each squared centered norm. -/
def dotObjective (D : ReadModel I H) (S F : Finset I) (K : Matrix I I ℝ) : ℝ :=
  ⟪centered S D.visible, centered F D.visible⟫_ℝ +
    centerWeight S ⬝ᵥ K *ᵥ centerWeight F

theorem centered_dot (D : ReadModel I H) (z : I → D.residual) (S F : Finset I) :
    ⟪centered S (D.gradient z), centered F (D.gradient z)⟫_ℝ =
      dotObjective D S F (gram ℝ z) := by
  simp only [dotObjective, ← weighted_center, weighted_dot, gradient_gram, add_mulVec,
    dotProduct_add]

theorem centered_sqNorm (D : ReadModel I H) (z : I → D.residual) (S : Finset I) :
    ‖centered S (D.gradient z)‖ ^ 2 = dotObjective D S S (gram ℝ z) := by
  rw [← real_inner_self_eq_norm_sq, centered_dot]

def actualDotValues (D : ReadModel I H) (O : Observations I) (S F : Finset I) (k : ℕ) : Set ℝ :=
  {v | ∃ z : I → D.residual, compatible D O z ∧
    wins (fun i ↦ Pairwise.normalizedDot (D.gradient z i) D.direction) F k ∧
    ⟪centered S (D.gradient z), centered F (D.gradient z)⟫_ℝ = v}

def gramDotValues (D : ReadModel I H) (O : Observations I) (S F : Finset I) (k : ℕ)
    (relax : Bool) : Set ℝ :=
  dotObjective D S F '' {K | certificate D O F k relax K}

/-- Each admissible Gram and each actual completion has the same centered-dot value as
its counterpart, with no rank or tie relaxation. -/
theorem conditionedDotValues (D : ReadModel I H) [FiniteDimensional ℝ D.residual]
    (O : Observations I) (S F : Finset I) (k : ℕ) :
    actualDotValues D O S F k = gramDotValues D O S F k false := by
  ext v
  constructor
  · rintro ⟨z, ho, hf, rfl⟩
    exact ⟨gram ℝ z, (certificate_iff_actual D O F k _).mpr ⟨z, rfl, ho, hf⟩,
      (centered_dot D z S F).symm⟩
  · rintro ⟨K, hK, rfl⟩
    obtain ⟨z, rfl, ho, hf⟩ := (certificate_iff_actual D O F k K).mp hK
    exact ⟨z, ho, hf, centered_dot D z S F⟩

theorem conditionedDotInfimum (D : ReadModel I H) [FiniteDimensional ℝ D.residual]
    (O : Observations I) (S F : Finset I) (k : ℕ) :
    sInf (actualDotValues D O S F k) = sInf (gramDotValues D O S F k false) :=
  congrArg sInf (conditionedDotValues D O S F k)

end GradientSelection.Conditioned

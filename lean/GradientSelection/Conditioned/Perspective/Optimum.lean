module

public import GradientSelection.Conditioned.Perspective
public import GradientSelection.Conditioned

/-! Compactness attains the lifted maximum. The strict ranking feasible set
has the same cosine infimum by its closure and positivity. -/

@[expose] public section

noncomputable section

namespace GradientSelection.Conditioned

open Matrix Module Set
open scoped InnerProductSpace

variable {I H : Type*} [Fintype I] [LinearOrder I] [NormedAddCommGroup H] [InnerProductSpace ℝ H]

def actualCosineValues (D : ReadModel I H) (O : Observations I) (S F : Finset I) (k : ℕ) : Set ℝ :=
  {v | ∃ z : I → D.residual, compatible D O z ∧
    wins (fun i ↦ Pairwise.normalizedDot (D.gradient z i) D.direction) F k ∧
    Pairwise.normalizedDot (centered S (D.gradient z)) (centered F (D.gradient z)) = v}

theorem actual_cosine_gram (D : ReadModel I H) (S F : Finset I) (z : I → D.residual) :
    (reciprocalCosine D S F (gram ℝ z))⁻¹ =
      Pairwise.normalizedDot (centered S (D.gradient z)) (centered F (D.gradient z)) := by
  rw [reciprocalCosine, inv_div, ← centered_dot D z S F, ← centered_sqNorm D z S,
    ← centered_sqNorm D z F, Real.sqrt_mul (sq_nonneg _), Real.sqrt_sq (norm_nonneg _),
    Real.sqrt_sq (norm_nonneg _)]
  rfl

theorem actual_cosine_values_iff_gram (D : ReadModel I H) [FiniteDimensional ℝ D.residual]
    (O : Observations I) (S F : Finset I) (k : ℕ) :
    actualCosineValues D O S F k =
      (fun K ↦ (reciprocalCosine D S F K)⁻¹) '' {K | certificate D O F k false K} := by
  ext v
  constructor
  · rintro ⟨z,hO,hF,rfl⟩
    exact ⟨gram ℝ z,(certificate_iff_actual D O F k _).2 ⟨z,rfl,hO,hF⟩,actual_cosine_gram D S F z⟩
  · rintro ⟨K,hK,rfl⟩
    obtain ⟨z,rfl,hO,hF⟩ := (certificate_iff_actual D O F k K).1 hK
    exact ⟨z,hO,hF,(actual_cosine_gram D S F z).symm⟩

/-- The normalized SDP has a positive attained maximum and its reciprocal
is the infimum of the actual positive cosines for the prescribed winning set. -/
theorem positive_cosine_perspective_optimum (D : ReadModel I H) [FiniteDimensional ℝ D.residual]
    (O : Observations I) (S F : Finset I) (k : ℕ)
    (hd : Fintype.card I ≤ finrank ℝ D.residual)
    (hF : ∃ K, certificate D O F k false K)
    (hC : ∀ K, certificate D O F k true K → 0 < dotObjective D S F K) :
    ∃ u : ℝ, 0 < u ∧ IsGreatest (perspectiveValues D O S F k) u ∧
      sInf (actualCosineValues D O S F k) = u⁻¹ := by
  let strict := {K | certificate D O F k false K}
  let weak := {K | certificate D O F k true K}
  let f := reciprocalCosine D S F
  let g (K) := (f K)⁻¹
  have hstrict : strict.Nonempty := hF
  have hsub : strict ⊆ weak := strict_subset_relaxed D O F k
  have hweak : weak.Nonempty := hstrict.mono hsub
  have he : closure strict = weak := certificate_closure D O F k hd hF
  have hclosed : IsClosed weak := relaxed_closed D O F k hd
  have hcompact : IsCompact weak := relaxed_compact D O F k hd
  have hfpos (K : Matrix I I ℝ) (hK : K ∈ weak) : 0 < f K := by
    have hK' : certificate D O F k true K := hK
    have hp := hC K hK'
    obtain ⟨hA,hB⟩ := norm_objectives_pos D S F hK'.1 hK'.2.1 hp
    exact div_pos (Real.sqrt_pos.mpr (mul_pos hA hB)) hp
  have hf : ContinuousOn f weak := by
    have hp := (Real.continuous_sqrt.comp ((continuous_dotObjective D S S).mul
      (continuous_dotObjective D F F))).continuousOn (s := weak)
    exact hp.div (continuous_dotObjective D S F).continuousOn (fun K hK ↦ (hC K hK).ne')
  have hg : ContinuousOn g weak := hf.inv₀ (fun K hK ↦ (hfpos K hK).ne')
  obtain ⟨K,hK,hmax⟩ := hcompact.exists_isMaxOn hweak hf
  let u := f K
  have hu : 0 < u := hfpos K hK
  have hmem : u ∈ perspectiveValues D O S F k :=
    (positive_cosine_perspective D O S F k hd hC _).2 ⟨hu.le,K,hK,le_rfl⟩
  have hupper : u ∈ upperBounds (perspectiveValues D O S F k) := by
    rw [positive_cosine_perspective_upperBounds D O S F k hd hC]
    rintro y ⟨J,hJ,rfl⟩
    exact hmax hJ
  refine ⟨u,hu,⟨hmem,hupper⟩,?_⟩
  rw [actual_cosine_values_iff_gram]
  change sInf (g '' strict) = g K
  have hmin (J : Matrix I I ℝ) (hJ : J ∈ weak) : g K ≤ g J :=
    (inv_le_inv₀ hu (hfpos J hJ)).mpr (hmax hJ)
  have hbound : ∀ y ∈ g '' strict, g K ≤ y := by
    rintro y ⟨J,hJ,rfl⟩
    exact hmin J (hsub hJ)
  refine le_antisymm ?_ (le_csInf (hstrict.image g) hbound)
  let C := weak ∩ g ⁻¹' Ici (sInf (g '' strict))
  have hCclosed : IsClosed C := hg.preimage_isClosed_of_isClosed hclosed isClosed_Ici
  have hContained : strict ⊆ C :=
    fun J hJ ↦ ⟨hsub hJ,csInf_le ⟨g K,hbound⟩ (mem_image_of_mem g hJ)⟩
  have hCl : closure strict ⊆ C := closure_minimal hContained hCclosed
  exact (hCl (he.symm ▸ hK)).2

end GradientSelection.Conditioned

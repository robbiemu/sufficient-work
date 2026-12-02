module

public import GradientSelection.Conditioned.Relaxation

/-! The exact selection-conditioned partial-Gram certificate and the inactive-rank
closed optimization of the centered dot. -/

@[expose] public section

noncomputable section

namespace GradientSelection.Conditioned

open Matrix Module Set
open scoped Matrix InnerProductSpace

variable {I H : Type*} [Fintype I] [LinearOrder I] [NormedAddCommGroup H] [InnerProductSpace ℝ H]
variable (D : ReadModel I H) [FiniteDimensional ℝ D.residual] (O : Observations I)
  (S F : Finset I) (k : ℕ)

/-- The diagonal caps also bound every unobserved entry. -/
theorem certificate_entry_bound {K : Matrix I I ℝ} {relax : Bool}
    (hK : certificate D O F k relax K) (i j : I) :
    |K i j| ≤ O.cap i * O.cap j := by
  obtain ⟨z, rfl⟩ := (exists_gram_iff (W := D.residual) K).mpr ⟨hK.1, hK.2.1⟩
  have hcap := ((compatible_iff_gram D O z).mpr hK.2.2.1).1
  exact (abs_real_inner_le_norm _ _).trans
    (mul_le_mul (hcap i) (hcap j) (norm_nonneg _) (O.cap_nonneg _))

/-- The closed semidefinite feasible region is compact when the rank budget is inactive. -/
theorem relaxed_compact (hd : Fintype.card I ≤ finrank ℝ D.residual) :
    IsCompact {K | certificate D O F k true K} := by
  let box : Set (Matrix I I ℝ) := {K | ∀ i j, K i j ∈
    Set.Icc (-(O.cap i * O.cap j)) (O.cap i * O.cap j)}
  have hbox : IsCompact box := isCompact_pi_infinite fun _ ↦ isCompact_pi_infinite fun _ ↦ isCompact_Icc
  refine hbox.of_isClosed_subset (relaxed_closed D O F k hd) ?_
  intro K hK i j
  exact abs_le.mp (certificate_entry_bound D O F k hK i j)

omit [FiniteDimensional ℝ D.residual] in
theorem continuous_dotObjective : Continuous (dotObjective D S F) := by
  unfold dotObjective
  fun_prop [Matrix.mulVec, dotProduct]

/-- With a genuinely feasible winning set, taking the closure of the affine comparisons
preserves the infimum and the relaxed program has an optimizer. -/
theorem closedProgramInfimum (hd : Fintype.card I ≤ finrank ℝ D.residual)
    (hF : ∃ K, certificate D O F k false K) :
    sInf (actualDotValues D O S F k) = sInf (gramDotValues D O S F k true) ∧
    ∃ K, certificate D O F k true K ∧
      dotObjective D S F K = sInf (actualDotValues D O S F k) := by
  let strict := {K | certificate D O F k false K}
  let weak := {K | certificate D O F k true K}
  let f := dotObjective D S F
  have hs : strict.Nonempty := hF
  have hsub : strict ⊆ weak := strict_subset_relaxed D O F k
  have hw : weak.Nonempty := hs.mono hsub
  have hcompact : IsCompact weak := relaxed_compact D O F k hd
  have hf : Continuous f := continuous_dotObjective D S F
  have hb : BddBelow (f '' weak) := hcompact.bddBelow_image hf.continuousOn
  have hbs := hb.mono (Set.image_mono (f := f) hsub)
  have lower (K : Matrix I I ℝ) (hK : K ∈ weak) : sInf (f '' strict) ≤ f K := by
    have hc : IsClosed {J | sInf (f '' strict) ≤ f J} := isClosed_le continuous_const hf
    have he : closure strict = weak := certificate_closure D O F k hd hF
    exact closure_minimal (fun J hJ ↦ csInf_le hbs (Set.mem_image_of_mem f hJ)) hc (he.symm ▸ hK)
  have eqInf : sInf (f '' strict) = sInf (f '' weak) := by
    refine le_antisymm (le_csInf (hw.image _) ?_) (csInf_le_csInf hb (hs.image _) (Set.image_mono hsub))
    rintro _ ⟨K, hK, rfl⟩
    exact lower K hK
  rw [conditionedDotInfimum D O S F k]
  refine ⟨eqInf, ?_⟩
  obtain ⟨K, hK, hmin⟩ := hcompact.exists_isMinOn hw hf.continuousOn
  refine ⟨K, hK, ?_⟩
  change f K = sInf (f '' strict)
  rw [eqInf]
  exact (IsLeast.csInf_eq ⟨Set.mem_image_of_mem f hK,
    fun _ ⟨_, hJ, he⟩ ↦ he ▸ hmin hJ⟩).symm

end GradientSelection.Conditioned

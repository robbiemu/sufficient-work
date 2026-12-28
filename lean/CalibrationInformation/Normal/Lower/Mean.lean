module

public import CalibrationInformation.Normal.Lower.Mean.Certificate
public import CalibrationInformation.Normal.Lower.Mean.Private

/-! Mean baseline extension over all integer common shifts. The same pair
of endpoint configurations witnesses admissibility and both estimates. -/

@[expose] public section

namespace CalibrationInformation.Normal.Lower

open Finset

namespace Mean

/-- Select the half-open piece of the global shift, then interpolate between
that piece's left and right endpoint vectors. -/
def atShift (top : Bool) (s : Shift) : Vector :=
  let z := shiftEquiv.symm s
  configuration z.1 top (fraction z.2)

private theorem atShift_mk (p : Piece) (k : Fin (count p)) (top : Bool) :
    atShift top (shiftEquiv ⟨p, k⟩) = configuration p top (fraction k) := by
  unfold atShift
  rw [shiftEquiv.symm_apply_apply]

private theorem sum_pieces (f : Shift → ℚ) :
    ∑ s, f s = ∑ p : Piece, ∑ k : Fin (count p), f (shiftEquiv ⟨p, k⟩) :=
  (shiftEquiv.sum_comp f).symm.trans (Fintype.sum_sigma _)

private theorem configuration_fits (p : Piece) (k : Fin (count p)) (top : Bool) :
    Fits (shiftValue (shiftEquiv ⟨p, k⟩)) (configuration p top (fraction k)) := by
  rw [shift_interpolation]
  exact mix_fits (atCut_fits p top false) (atCut_fits p top true) (fraction_range k)

theorem atShift_fits (s : Shift) :
    Fits (shiftValue s) (atShift false s) ∧ Fits (shiftValue s) (atShift true s) ∧
      ∀ j : HighCol, j.val < 2 → atShift false s j = 0 := by
  obtain ⟨⟨p, k⟩, rfl⟩ := shiftEquiv.surjective s
  simp only [atShift_mk]
  refine ⟨configuration_fits p k false, configuration_fits p k true, ?_⟩
  intro j hj
  simp [configuration, mix, atCut_reserve p false j hj, atCut_reserve p true j hj]

theorem common_sum : (NormalBankCount.shifts : ℚ)*(7057383/1000) ≤
    ∑ s, (quadratic (atShift true s) - quadratic (atShift false s)) := by
  rw [sum_pieces]
  simp only [atShift_mk]
  refine common_certificate.trans_eq (sum_congr rfl fun p _ ↦ ?_)
  simp only [sum_sub_distrib, configuration, sum_quadratic _ (count_pos p), commonPiece, mul_sub]

theorem private_sum : (NormalBankCount.shifts : ℚ)*(251730/1000) ≤
    ∑ s, endpointPrivate (atShift false s) (atShift true s) := by
  rw [sum_pieces]
  simp only [atShift_mk]
  refine private_certificate.trans (sum_le_sum fun p _ ↦ ?_)
  exact private_le_sum (count p) _ _ _ _
    (sum_linear _ (count_pos p) (atCut p false false) (atCut p false true))
    (sum_linear _ (count_pos p) (atCut p true false) (atCut p true true))

end Mean

/-- The corrected common quadratic and private linear mean bounds on the
normal bank, with the low reserve coordinates fixed to zero at every shift. -/
theorem endpointMean : EndpointMean :=
  ⟨Mean.atShift false, Mean.atShift true, Mean.atShift_fits, Mean.common_sum, Mean.private_sum⟩

end CalibrationInformation.Normal.Lower

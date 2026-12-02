module

public import GradientSelection.Conditioned.Objective
public import Mathlib.Analysis.Convex.Topology
import Mathlib.Tactic.FunProp
import Mathlib.Tactic.Ring

/-! When the rank budget admits every matrix rank, interpolation from a genuine winner
gives exactly the closure of its strict feasible set. -/

@[expose] public section

noncomputable section

namespace GradientSelection.Conditioned

open Matrix Module Set
open scoped InnerProductSpace Matrix

private theorem cutoff_relax {tie : Bool} {u v : ℝ} (h : cutoff tie u v) : cutoff true u v := by
  cases tie
  · exact le_of_lt h
  · exact h

private theorem signedCut_relax {tie : Bool} {qi qj vi vj : ℝ}
    (h : signedCut tie qi qj vi vj) : signedCut true qi qj vi vj := by
  unfold signedCut at *
  split <;> rename_i hp
  · rw [ite_eq_left hp] at h
    exact cutoff_relax h
  · rw [ite_eq_right hp] at h
    split <;> rename_i hn
    · rw [ite_eq_left hn] at h
      exact cutoff_relax h
    · rw [ite_eq_right hn] at h
      split <;> simp_all

private theorem cutoff_mix (tie : Bool) {a b u v x y : ℝ} (ha : 0 ≤ a) (hb : 0 < b)
    (huv : cutoff true u v) (hxy : cutoff tie x y) :
    cutoff tie (a * u + b * x) (a * v + b * y) := by
  cases tie
  · exact add_lt_add_of_le_of_lt (mul_le_mul_of_nonneg_left huv ha) (mul_lt_mul_of_pos_left hxy hb)
  · exact add_le_add (mul_le_mul_of_nonneg_left huv ha) (mul_le_mul_of_nonneg_left hxy hb.le)

private theorem signedCut_mix (tie : Bool) {a b qi qj u v x y : ℝ} (ha : 0 ≤ a) (hb : 0 < b)
    (huv : signedCut true qi qj u v) (hxy : signedCut tie qi qj x y) :
    signedCut tie qi qj (a * u + b * x) (a * v + b * y) := by
  by_cases hp : 0 < qi ∧ 0 < qj
  · simp only [signedCut, ite_eq_left hp, add_div, mul_div_assoc] at *
    exact cutoff_mix tie ha hb huv hxy
  by_cases hn : qi < 0 ∧ qj < 0
  · simp only [signedCut, ite_eq_right hp, ite_eq_left hn, add_div, mul_div_assoc] at *
    exact cutoff_mix tie ha hb huv hxy
  simpa only [signedCut, ite_eq_right hp, ite_eq_right hn] using hxy

variable {I H : Type*} [Fintype I] [LinearOrder I] [NormedAddCommGroup H] [InnerProductSpace ℝ H]
variable (D : ReadModel I H) (O : Observations I) (F : Finset I) (k : ℕ)

/-- The matrix rank budget drops out under the stated dimension hypothesis. -/
theorem certificate_of_large_dimension (hd : Fintype.card I ≤ finrank ℝ D.residual)
    (relax : Bool) (K : Matrix I I ℝ) :
    certificate D O F k relax K ↔ K.PosSemidef ∧ fitsObservations O K ∧ gramWins D F k relax K :=
  ⟨fun h ↦ ⟨h.1, h.2.2⟩, fun h ↦ ⟨h.1, K.rank_le_card_width.trans hd, h.2⟩⟩

theorem strict_subset_relaxed :
    {K | certificate D O F k false K} ⊆ {K | certificate D O F k true K} := by
  rintro K ⟨hp, hr, ho, hcard, hw⟩
  exact ⟨hp, hr, ho, hcard, fun i hi j hj ↦ signedCut_relax (hw i hi j hj)⟩

omit [Fintype I] [LinearOrder I] in
private theorem signedCut_closed (qi qj : ℝ) (u v : Matrix I I ℝ → ℝ)
    (hu : Continuous u) (hv : Continuous v) :
    IsClosed {K | signedCut true qi qj (u K) (v K)} := by
  by_cases hp : 0 < qi ∧ 0 < qj
  · simp only [signedCut, ite_eq_left hp, cutoff, ↓reduceIte]
    exact isClosed_le (hu.div_const _) (hv.div_const _)
  by_cases hn : qi < 0 ∧ qj < 0
  · simp only [signedCut, ite_eq_right hp, ite_eq_left hn, cutoff, ↓reduceIte]
    exact isClosed_le (hv.div_const _) (hu.div_const _)
  simp only [signedCut, ite_eq_right hp, ite_eq_right hn]
  exact isClosed_const

/-- The relaxed feasible set is closed with inactive rank. -/
theorem relaxed_closed (hd : Fintype.card I ≤ finrank ℝ D.residual) :
    IsClosed {K | certificate D O F k true K} := by
  simp only [certificate_of_large_dimension D O F k hd, fitsObservations, gramWins, Bool.true_or,
    Set.ofPred_and, Set.ofPred_forall]
  refine isClosed_setOfPred_posSemidef.inter (IsClosed.inter (IsClosed.inter ?_ ?_) (isClosed_const.inter ?_))
  · exact isClosed_iInter fun i ↦ isClosed_le (by fun_prop) continuous_const
  · exact isClosed_iInter fun i ↦ isClosed_iInter fun j ↦ isClosed_iInter fun _ ↦
      isClosed_eq (by fun_prop) continuous_const
  · exact isClosed_iInter fun i ↦ isClosed_iInter fun _ ↦ isClosed_iInter fun j ↦
      isClosed_iInter fun _ ↦ signedCut_closed _ _ _ _ (by fun_prop) (by fun_prop)

private theorem openSegment_strict (hd : Fintype.card I ≤ finrank ℝ D.residual)
    {K T : Matrix I I ℝ} (hK : certificate D O F k true K) (hT : certificate D O F k false T) :
    openSegment ℝ K T ⊆ {J | certificate D O F k false J} := by
  rintro _ ⟨a, b, ha, hb, hab, rfl⟩
  rcases hK with ⟨hpK, _, ⟨hcapK, hentryK⟩, _, hwK⟩
  rcases hT with ⟨hpT, _, ⟨hcapT, hentryT⟩, hc, hwT⟩
  refine (certificate_of_large_dimension D O F k hd _ _).mpr
    ⟨(hpK.smul ha.le).add (hpT.smul hb.le), ⟨?_, ?_⟩, hc, ?_⟩
  · intro i
    change a * K i i + b * T i i ≤ _
    calc
      _ ≤ a * O.cap i ^ 2 + b * O.cap i ^ 2 := add_le_add
        (mul_le_mul_of_nonneg_left (hcapK i) ha.le) (mul_le_mul_of_nonneg_left (hcapT i) hb.le)
      _ = _ := by rw [← add_mul, hab, one_mul]
  · intro i j h
    change a * K i j + b * T i j = _
    rw [hentryK i j h, hentryT i j h, ← add_mul, hab, one_mul]
  · intro i hi j hj
    have expand (u : I) : ‖D.visible u‖ ^ 2 + (a • K + b • T) u u =
        a * (‖D.visible u‖ ^ 2 + K u u) + b * (‖D.visible u‖ ^ 2 + T u u) := by
      change _ + (a * K u u + b * T u u) = _
      calc
        _ = (a + b) * ‖D.visible u‖ ^ 2 + (a * K u u + b * T u u) := by rw [hab, one_mul]
        _ = _ := by ring
    rw [expand, expand]
    exact signedCut_mix _ ha.le hb (hwK i hi j hj) (hwT i hi j hj)

/-- Every relaxed matrix is approached from the open segment to any genuine winning matrix. -/
theorem certificate_closure (hd : Fintype.card I ≤ finrank ℝ D.residual)
    (hF : ∃ K, certificate D O F k false K) :
    closure {K | certificate D O F k false K} = {K | certificate D O F k true K} := by
  apply Subset.antisymm (closure_minimal (strict_subset_relaxed ..) (relaxed_closed D O F k hd))
  intro K hK
  obtain ⟨T, hT⟩ := hF
  exact closure_mono (openSegment_strict D O F k hd hK hT) <|
    segment_subset_closure_openSegment (left_mem_segment ℝ K T)

end GradientSelection.Conditioned

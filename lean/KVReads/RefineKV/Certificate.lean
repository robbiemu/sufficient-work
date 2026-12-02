module

public import KVReads.RefineKV.Soundness
public import KVReads.RefineKV.State
import Mathlib.Tactic

/-! Connect the cached totals to the row-level attention certificate. -/

@[expose] public section

open scoped BigOperators

namespace KVReads.RefineKV

variable {P V : Type*} [NormedAddCommGroup V]

/-- The real identity underlying the scaled computation of the small
mass-redistribution coefficient. -/
theorem cosh_sub_one_eq_stable (delta : ℝ) :
    Real.cosh delta - 1 =
      (1 / 2 : ℝ) * Real.exp delta * (1 - Real.exp (-delta)) ^ 2 := by
  rw [Real.cosh_eq, Real.exp_neg]
  have h : Real.exp delta ≠ 0 := (Real.exp_pos delta).ne'
  field_simp
  ring

/-- The coefficients kept by the reader, formed from the exact model of each page. -/
noncomputable def tableOfPages (pages : P → Page V) (suffixMass Vmax : ℝ) : PageTable P :=
  ⟨suffixMass, fun p => (pages p).centroidMass, fun p => (pages p).exactMass,
    fun p => (pages p).massMargin, fun p => (pages p).distortion Vmax⟩

variable [Fintype P] [DecidableEq P]

omit [DecidableEq P] in
theorem tableOfPages_valid (pages : P → Page V) (suffixMass Vmax : ℝ)
    (hMax : 0 ≤ Vmax) (hMass : 0 < suffixMass + ∑ p, (pages p).centroidMass) :
    (tableOfPages pages suffixMass Vmax).Valid :=
  ⟨hMass, fun p => (pages p).gain_bounds.1,
    fun p => (pages p).gain_bounds.2, fun p => (pages p).distortion_nonneg hMax⟩

theorem totals_tableOfPages (pages : P → Page V) (opened : Finset P) (suffixMass Vmax : ℝ) :
    (tableOfPages pages suffixMass Vmax).totals opened =
      ⟨mixedMass pages opened suffixMass, remainingMargin pages opened,
        remainingDistortion pages opened Vmax⟩ := by
  rw [mixedMass_eq_initial_add_gains]
  rfl

variable [NormedSpace ℝ V]

/-- The retained totals evaluate the exact-real RefineKV bound for the actual
mixed output made from those open pages and the exact suffix. -/
theorem cachedBound_sound (pages : P → Page V) (opened : Finset P)
    (suffixMass : ℝ) (suffixValue : V) (Vmax : ℝ) (hV : 0 < Vmax)
    (hs : 0 ≤ suffixMass) (hsval : ‖suffixValue‖ ≤ Vmax) (hcap : ∀ p, (pages p).cap ≤ Vmax)
    (hInitial : 0 < suffixMass + ∑ p, (pages p).centroidMass) :
    ‖denseOutput pages suffixMass suffixValue - mixedOutput pages opened suffixMass suffixValue‖
      ≤ Vmax * ((tableOfPages pages suffixMass Vmax).totals opened).bound := by
  have hValid := tableOfPages_valid pages suffixMass Vmax hV.le hInitial
  have hMass := PageTable.totals_mass_pos hValid opened
  rw [totals_tableOfPages] at hMass
  rw [totals_tableOfPages, Totals.bound_eq]
  exact mixed_error_le pages opened suffixMass suffixValue Vmax hV hs hsval hcap hMass

/-- One exact page expansion maintains the certificate without recomputing the
totals for the other pages. -/
theorem updatedBound_sound (pages : P → Page V) (opened : Finset P) {p : P}
    (hp : p ∉ opened) (suffixMass : ℝ) (suffixValue : V) (Vmax : ℝ) (hV : 0 < Vmax)
    (hs : 0 ≤ suffixMass) (hsval : ‖suffixValue‖ ≤ Vmax) (hcap : ∀ p, (pages p).cap ≤ Vmax)
    (hInitial : 0 < suffixMass + ∑ p, (pages p).centroidMass) :
    ‖denseOutput pages suffixMass suffixValue -
        mixedOutput pages (insert p opened) suffixMass suffixValue‖ ≤
      Vmax * (((tableOfPages pages suffixMass Vmax).totals opened).update
        (pages p).centroidMass (pages p).exactMass (pages p).massMargin
        ((pages p).distortion Vmax)).bound := by
  have hNext := cachedBound_sound pages (insert p opened) suffixMass suffixValue Vmax hV hs
    hsval hcap hInitial
  rw [PageTable.totals_insert _ opened hp] at hNext
  exact hNext

end KVReads.RefineKV

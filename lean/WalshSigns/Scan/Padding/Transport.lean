module

public import WalshSigns.Scan.Padding.Index
public import WalshSigns.Scan.Blocks.Run
import Mathlib.Algebra.BigOperators.Group.Finset.Basic

/-! Original and padded rows have the same squared energy, and signing a padded
row gives exactly the same sum as using the surviving signs on the input row. -/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Padding

open CappedEnergy (Slots energy total weighted)
open Outer (Row)

variable {m d : ℕ}

theorem energy_pad (x : Fin d → ℝ) : energy (pad x) = energy x := by
  symm
  apply Fintype.sum_of_injective (index d) (index d).injective
  · intro k hk
    simp [pad_zero x k hk]
  · intro j
    rw [pad_index]

theorem total_pad (x : Fin d → ℝ) (s : Slots (height d) → ℝ) :
    total (pad x) s = total x (unpad d s) := by
  symm
  apply Fintype.sum_of_injective (index d) (index d).injective
  · intro k hk
    simp [pad_zero x k hk]
  · intro j
    rw [pad_index]
    rfl

/-- No restriction on the matrix entries used outside the original range.
Both integer channels vanish there. -/
theorem affine_pad (A : Outer.Table d) (U V : Outer.Cells m d) (R : ℕ)
    (r : Row m d) (v : Slots (height d) → ℝ) (hv : ∀ j, v (index d j) = A r.2 j)
    (k : Slots (height d)) :
    pad (Outer.affine A U V R r) k =
      (((pad (U r.1) k : ℤ) : ℝ) + (pad (V r.1) k : ℤ) * v k) / R := by
  by_cases hk : k ∈ Set.range (index d)
  · obtain ⟨j, rfl⟩ := hk
    simp only [pad_index, hv, Outer.affine]
  · simp [pad_zero _ k hk]

variable (w : Row m d → ℝ) (a : Row m d → Fin d → ℝ)

theorem guarantees (s : Slots (height d) → ℝ) {D : ℝ}
    (hs : CappedEnergy.Guarantees w D (fun r => pad (a r)) s) :
    Outer.Guarantees w D a (unpad d s) := by
  obtain ⟨hsgn, hsum, hw⟩ := hs
  refine ⟨fun j => hsgn (index d j), ?_, ?_⟩
  · intro r
    rw [← total_pad]
    exact hsum r
  · simpa only [total_pad, weighted, energy_pad] using hw

def direction (d : ℕ) (out : Blocks.Run (Row m d) (height d)) : Outer.Direction m d :=
  ⟨unpad d out.signs, out.z, out.v⟩

theorem transport (out : Blocks.Run (Row m d) (height d)) {D : ℝ}
    (hs : CappedEnergy.Guarantees w D (fun r => pad (a r)) out.signs ∧
      (∀ r, out.z r = total (pad (a r)) out.signs) ∧
      (∀ r, out.v r = energy (pad (a r)))) :
    let ans := direction d out
    Outer.Guarantees w D a ans.signs ∧
      (∀ r, ans.z r = total (a r) ans.signs) ∧
      (∀ r, ans.v r = energy (a r)) := by
  exact ⟨guarantees w a _ hs.1, fun r => (hs.2.1 r).trans (total_pad _ _),
    fun r => (hs.2.2 r).trans (energy_pad _)⟩

end WalshSigns.Scan.Padding

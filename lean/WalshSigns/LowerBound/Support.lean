module

public import WalshSigns.Definitions
public import Mathlib.Data.Fintype.BigOperators
public import Mathlib.Data.Fintype.EquivFin
public import Mathlib.Data.Nat.Log

/-! The support for a matching bank contains the origin and all coordinate vectors.
Its remaining points can take arbitrary signs, and there are at most `m` such assignments. -/

namespace WalshSigns.LowerBound

@[expose] public section

noncomputable section

/-- The cube point with a single one in coordinate `p`. -/
def axis {k : ℕ} (p : Fin k) : Bits k := fun q => if q = p then 1 else 0

theorem dot_axis {k : ℕ} (t : Bits k) (p : Fin k) : dot t (axis p) = t p := by
  simp [dot, axis, mul_ite]

private theorem axis_injective {k : ℕ} : Function.Injective (axis (k := k)) := by
  intro p q h
  by_contra hpq
  have hp := congrFun h p
  simp [axis, hpq] at hp

private theorem axis_ne_zero {k : ℕ} (p : Fin k) : axis p ≠ 0 := by
  intro h
  have hp := congrFun h p
  simp [axis] at hp

/-- The values of an affine character on this frame determine its constant and frequency. -/
def frame (k : ℕ) : Finset (Bits k) := insert 0 (Finset.univ.image axis)

theorem card_frame (k : ℕ) : (frame k).card = k + 1 := by
  have h : (0 : Bits k) ∉ Finset.univ.image axis := by
    simpa using (axis_ne_zero (k := k))
  simp [frame, h, Finset.card_image_of_injective _ axis_injective]

/-- Extend the frame to the prescribed cardinality. Counting the difference leaves at
most `⌊log₂ m⌋` free signs. -/
theorem exists_support (k m : ℕ) :
    ∃ S : Finset (Bits k), frame k ⊆ S ∧
      S.card = min (2 ^ k) (k + 1 + Nat.log 2 m) ∧
      (S \ frame k).card ≤ Nat.log 2 m := by
  have hcube : (Finset.univ : Finset (Bits k)).card = 2 ^ k := by simp
  have hsmall : (frame k).card ≤ min (2 ^ k) (k + 1 + Nat.log 2 m) := by
    apply le_min
    · rw [← hcube]
      exact Finset.card_le_card (Finset.subset_univ _)
    · rw [card_frame]
      omega
  have hlarge : min (2 ^ k) (k + 1 + Nat.log 2 m) ≤
      (Finset.univ : Finset (Bits k)).card := hcube ▸ min_le_left _ _
  obtain ⟨S, hframe, _, hsize⟩ :=
    Finset.exists_subsuperset_card_eq (Finset.subset_univ _) hsmall hlarge
  refine ⟨S, hframe, hsize, ?_⟩
  rw [Finset.card_sdiff_of_subset hframe, hsize, card_frame]
  omega

/-- Enumerate every assignment on the free points using a bank of exactly `m` rows.
The inverse of an embedding pads any spare entries with a repeated assignment. -/
theorem enumerate_assignments {k m : ℕ} (hm : 0 < m) (R : Finset (Bits k))
    (hR : R.card ≤ Nat.log 2 m) :
    ∃ enumerate : Fin m → (R → ZMod 2), Function.Surjective enumerate := by
  have hcard : Fintype.card (R → ZMod 2) ≤ Fintype.card (Fin m) := by
    simpa only [Fintype.card_fun, ZMod.card, Fintype.card_coe, Fintype.card_fin] using
      (Nat.pow_le_of_le_log hm.ne' hR)
  obtain ⟨e⟩ := Function.Embedding.nonempty_of_card_le hcard
  exact ⟨Function.invFun e, Function.invFun_surjective e.injective⟩

end

end

end WalshSigns.LowerBound

module

public import WalshSigns.LowerBound.Support

/-! Each sign pattern on the support has a unique representative whose bits vanish
on the frame, up to multiplication by an affine Walsh character. The matching
equation is written additively in `ZMod 2`. -/

namespace WalshSigns.LowerBound

@[expose] public section

noncomputable section

/-- The free signs, extended by the positive sign (bit zero) everywhere else. -/
def extendAssignment {k : ℕ} (R : Finset (Bits k)) (w : R → ZMod 2) (j : Bits k) :
    ZMod 2 := if h : j ∈ R then w ⟨j, h⟩ else 0

/-- The global phase is forced by the mask at zero. Its value together with the
mask at an axis forces the associated frequency coordinate. -/
def matchingFrequency {k : ℕ} (s : Bits k → ZMod 2) : Bits k :=
  fun p => s 0 - s (axis p)

private theorem matches_frame {k : ℕ} (s : Bits k → ZMod 2) {j : Bits k}
    (hj : j ∈ frame k) : dot (matchingFrequency s) j + s j = s 0 := by
  rcases Finset.mem_insert.mp hj with rfl | hj
  · simp [dot]
  · obtain ⟨p, _, rfl⟩ := Finset.mem_image.mp hj
    simp [dot_axis, matchingFrequency]

/-- Once the affine character is fixed, each sign on the remaining support is forced. -/
def residual {k : ℕ} (S : Finset (Bits k)) (s : Bits k → ZMod 2) :
    ↥(S \ frame k) → ZMod 2 :=
  fun j => s 0 - (dot (matchingFrequency s) j + s j)

/-- The product of the mask, its representative, and the matching character
has the same sign on the entire support. -/
theorem matches_support {k : ℕ} (S : Finset (Bits k)) (s : Bits k → ZMod 2)
    {j : Bits k} (hj : j ∈ S) :
    dot (matchingFrequency s) j + s j +
      extendAssignment (S \ frame k) (residual S s) j = s 0 := by
  by_cases h : j ∈ frame k
  · have hn : j ∉ S \ frame k := by simp [h]
    simpa [extendAssignment, hn] using matches_frame s h
  · have he : j ∈ S \ frame k := Finset.mem_sdiff.mpr ⟨hj, h⟩
    simp [extendAssignment, he, residual]

/-- Uniqueness identifies the free assignments with the coset representatives in
the paper. Reading the matching equation on the frame recovers the phase and
frequency, and reading it on the remaining support recovers the assignment. -/
theorem unique_match {k : ℕ} {S : Finset (Bits k)} (hS : frame k ⊆ S)
    (s : Bits k → ZMod 2) (c : ZMod 2) (t : Bits k) (w : ↥(S \ frame k) → ZMod 2)
    (h : ∀ j ∈ S, dot t j + s j + extendAssignment (S \ frame k) w j = c) :
    c = s 0 ∧ t = matchingFrequency s ∧ w = residual S s := by
  have hpin (j : Bits k) (hj : j ∈ frame k) : dot t j + s j = c := by
    have hn : j ∉ S \ frame k := by simp [hj]
    simpa [extendAssignment, hn] using h j (hS hj)
  have hc : c = s 0 := by
    simpa [dot] using (hpin 0 (by simp [frame])).symm
  have ht : t = matchingFrequency s := by
    funext p
    apply eq_sub_iff_add_eq.mpr
    simpa only [dot_axis, hc] using hpin (axis p) (by simp [frame])
  refine ⟨hc, ht, ?_⟩
  funext j
  apply eq_sub_iff_add_eq.mpr
  rw [add_comm]
  simpa [extendAssignment, j.property, ht, hc] using h j (Finset.mem_sdiff.mp j.property).1

end

end

end WalshSigns.LowerBound

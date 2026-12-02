module

public import GradientSelection.Centered.TwoLengths

/-! The exact Minkowski sum of arbitrary finitely many independent closed radial intervals
in a common residual space of dimension at least two. -/

@[expose] public section

noncomputable section

namespace GradientSelection.Centered

open Module Set
open scoped BigOperators

variable {I E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
  [FiniteDimensional ℝ E]

/-- The manuscript's largest dominant-row deficit, truncated below at zero. -/
def lowerRadius (A : Finset I) (l R : I → ℝ) : ℝ :=
  (insert 0 (A.image fun i ↦ l i - ((∑ j ∈ A, R j) - R i))).max' (Finset.insert_nonempty ..)

theorem lowerRadius_le_iff (A : Finset I) (l R : I → ℝ) (t : ℝ) :
    lowerRadius A l R ≤ t ↔ 0 ≤ t ∧ ∀ i ∈ A, l i - ((∑ j ∈ A, R j) - R i) ≤ t := by
  simp [lowerRadius, Finset.max'_le_iff]

theorem lowerRadius_nonneg (A : Finset I) (l R : I → ℝ) : 0 ≤ lowerRadius A l R :=
  ((lowerRadius_le_iff A l R _).mp le_rfl).1

theorem lowerRadius_le_sum (A : Finset I) (l R : I → ℝ) (hl : ∀ i, 0 ≤ l i)
    (hu : ∀ i, l i ≤ R i) : lowerRadius A l R ≤ ∑ i ∈ A, R i := by
  have hR i := (hl i).trans (hu i)
  refine (lowerRadius_le_iff ..).mpr ⟨Finset.sum_nonneg (fun i _ ↦ hR i), ?_⟩
  intro i hi
  have h := Finset.single_le_sum (f := R) (fun j _ ↦ hR j) hi
  linarith [hu i]

variable [DecidableEq I]

/-- A target vector lies in the finite sum of closed annuli exactly when its length lies
in the interval printed in Appendix B. The witnesses are individual rows in the given
space, with no constraint on their orientations. The empty sum is included. -/
theorem sum_annuli_iff (hd : 2 ≤ finrank ℝ E) (A : Finset I)
    (l R : I → ℝ) (hl : ∀ i, 0 ≤ l i) (hu : ∀ i, l i ≤ R i) (v : E) :
    (∃ z : I → E, (∀ i ∈ A, ‖z i‖ ∈ Icc (l i) (R i)) ∧ ∑ i ∈ A, z i = v) ↔
      ‖v‖ ∈ Icc (lowerRadius A l R) (∑ i ∈ A, R i) := by
  constructor
  · rintro ⟨z, hz, rfl⟩
    have bound (B : Finset I) (hB : B ⊆ A) : ‖∑ j ∈ B, z j‖ ≤ ∑ j ∈ B, R j :=
      (norm_sum_le ..).trans (Finset.sum_le_sum fun j hj ↦ (hz j (hB hj)).2)
    refine ⟨(lowerRadius_le_iff ..).mpr ⟨norm_nonneg _, ?_⟩, bound A Finset.Subset.rfl⟩
    intro i hi
    have hsplit := Finset.add_sum_erase A z hi
    have hupp := Finset.add_sum_erase A R hi
    have hzi : z i = ∑ j ∈ A, z j - ∑ j ∈ A.erase i, z j := by rw [← hsplit, add_sub_cancel_right]
    have hnorm : ‖z i‖ ≤ ‖∑ j ∈ A, z j‖ + ‖∑ j ∈ A.erase i, z j‖ := by
      conv_lhs => rw [hzi]
      exact norm_sub_le ..
    linarith [bound (A.erase i) (Finset.erase_subset _ _), (hz i hi).1]
  · induction A using Finset.induction_on generalizing v with
    | empty =>
      rintro ⟨_, h⟩
      have hv : v = 0 := norm_le_zero_iff.mp (by simpa using h)
      exact ⟨0, by simp, by simp [hv]⟩
    | @insert i A hi ih =>
      rintro ⟨hlo, hhi⟩
      have hrow := ((lowerRadius_le_iff ..).mp hlo).2
      simp only [Finset.sum_insert hi] at hhi hrow
      let u := ∑ j ∈ A, R j
      have hli : l i - u ≤ ‖v‖ := by
        have h := hrow i (Finset.mem_insert_self ..)
        dsimp [u]
        linarith only [h]
      have hL : lowerRadius A l R - R i ≤ ‖v‖ := by
        apply sub_le_iff_le_add.mpr
        apply (lowerRadius_le_iff ..).mpr
        refine ⟨add_nonneg (norm_nonneg _) ((hl i).trans (hu i)), ?_⟩
        intro j hj
        have h := hrow j (Finset.mem_insert_of_mem hj)
        linarith only [h]
      obtain ⟨x, y, hx, hy, hxy, hyx, ht⟩ := split_radii (lowerRadius_nonneg A l R)
        (hl i) (lowerRadius_le_sum A l R hl hu) (hu i) (norm_nonneg v) hL hli
        (by simpa [add_comm] using hhi)
      obtain ⟨X, Y, hX, hY, hsum⟩ := two_lengths_with_sum hd v
        ((lowerRadius_nonneg A l R).trans hx.1) ((hl i).trans hy.1) hxy hyx ht
      obtain ⟨z, hz, he⟩ := ih X (hX ▸ hx)
      refine ⟨Function.update z i Y, ?_, ?_⟩
      · intro j hj
        rcases Finset.mem_insert.mp hj with rfl | hj
        · simpa [hY] using hy
        · have hji : j ≠ i := fun h ↦ hi (h ▸ hj)
          simpa [Function.update_of_ne hji] using hz j hj
      · rw [Finset.sum_insert hi, Function.update_self]
        have heq : ∑ j ∈ A, Function.update z i Y j = ∑ j ∈ A, z j := by
          apply Finset.sum_congr rfl
          intro j hj
          have hji : j ≠ i := fun h ↦ hi (h ▸ hj)
          exact Function.update_of_ne hji ..
        rw [heq, he, add_comm, hsum]

end GradientSelection.Centered

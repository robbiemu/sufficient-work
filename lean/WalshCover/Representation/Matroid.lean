module

public import WalshCover.Representation.Defs
public import Mathlib.Basic.Real.Basic
public import Mathlib.Combinatorics.Matroid.IndepAxioms
public import Mathlib.Combinatorics.Matroid.Rank.ENat
public import Mathlib.LinearAlgebra.Dimension.Constructions
public import Mathlib.LinearAlgebra.Matrix.Determinant.Basic

/-! The real column matroid of `[A | I]` and its two distinguished bases. -/

@[expose] public section

namespace WalshCover

open Submodule

section Augmentation

variable {α V : Type} [AddCommGroup V] [Module ℝ V] {v : α → V} {I J : Set α}

private theorem finrank_span_image (hI : LinearIndepOn ℝ v I) :
    Module.finrank ℝ (span ℝ (v '' I)) = I.ncard := by
  rw [finrank_span_set_eq_ncard hI.id_image, hI.injOn.ncard_image]

/-- A larger independent family has a vector outside the smaller family's span. -/
theorem linearIndepOn_augment [Module.Finite ℝ V] (hI : LinearIndepOn ℝ v I)
    (hJ : LinearIndepOn ℝ v J) (hlt : I.ncard < J.ncard) :
    ∃ e ∈ J, e ∉ I ∧ LinearIndepOn ℝ v (insert e I) := by
  have h : ¬ v '' J ⊆ span ℝ (v '' I) := by
    rw [← finrank_span_image hI, ← finrank_span_image hJ] at hlt
    exact fun hsub => hlt.not_ge (finrank_mono (span_le.mpr hsub))
  obtain ⟨_, ⟨e, he, rfl⟩, hv⟩ := Set.not_subset.mp h
  exact ⟨e, he, fun hi => hv (subset_span ⟨e, hi, rfl⟩), hI.insert hv⟩

end Augmentation

variable {ι : Type} [Fintype ι] [DecidableEq ι] (A : Matrix ι ι ℝ)

/-- The two blocks of `[A | I]`, indexed by disjoint copies of `ι`. -/
noncomputable def column : ι ⊕ ι → ι → ℝ :=
  Sum.elim A.col (1 : Matrix ι ι ℝ).col

/-- The matroid of real linear independence of the labeled columns. -/
def columnMatroid : Matroid (ι ⊕ ι) :=
  (IndepMatroid.ofFinite Set.finite_univ (LinearIndepOn ℝ (column A))
    (linearIndepOn_empty _ _) (fun _ _ hJ hIJ => hJ.mono hIJ)
    (fun _ _ => linearIndepOn_augment) (fun _ _ => Set.subset_univ _)).matroid

theorem columnMatroid_ground : (columnMatroid A).E = Set.univ := rfl

theorem columnMatroid_indep_iff (I : Set (ι ⊕ ι)) :
    (columnMatroid A).Indep I ↔ LinearIndepOn ℝ (column A) I := Iff.rfl

private theorem isBase_of_full_size {I : Set (ι ⊕ ι)}
    (hI : LinearIndepOn ℝ (column A) I) (hcard : I.ncard = Fintype.card ι) :
    (columnMatroid A).IsBase I := by
  refine Matroid.isBase_iff_maximal_indep.mpr ⟨hI, ?_⟩
  intro J hJ hIJ
  rw [columnMatroid_indep_iff] at hJ
  have hle : J.ncard ≤ I.ncard := by
    rw [hcard, ← Module.finrank_pi ℝ, ← finrank_span_image hJ]
    exact finrank_le _
  exact (Set.eq_of_subset_of_ncard_le hIJ hle).ge

theorem isBase_left (hA : A.det ≠ 0) : (columnMatroid A).IsBase (left ι) := by
  apply isBase_of_full_size A _ (ncard_left ι)
  rw [left, linearIndepOn_range_iff Sum.inl_injective]
  exact Matrix.linearIndependent_cols_of_det_ne_zero hA

theorem isBase_right : (columnMatroid A).IsBase (right ι) := by
  apply isBase_of_full_size A _ (ncard_right ι)
  rw [right, linearIndepOn_range_iff Sum.inr_injective]
  exact Matrix.linearIndependent_cols_of_det_ne_zero (A := 1) (by simp)

theorem columnMatroid_rank : (columnMatroid A).eRank = Fintype.card ι := by
  rw [← (isBase_right A).encard_eq_eRank, ← (Set.toFinite _).cast_ncard_eq, ncard_right]

end WalshCover

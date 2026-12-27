module

public import SharedAxes.Nuclear
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Elementary consequences of the attained dual formulation of the nuclear norm. -/

@[expose] public section

noncomputable section

namespace SharedAxes

open Matrix Finset

variable {m n k : ℕ}

theorem pairing_right_add (W C D : Matrix (Fin m) (Fin n) ℝ) :
    pairing W (C + D) = pairing W C + pairing W D := by
  simp only [pairing,Matrix.add_apply,mul_add,sum_add_distrib]

theorem pairing_right_smul (W C : Matrix (Fin m) (Fin n) ℝ) (r : ℝ) :
    pairing W (r • C) = r * pairing W C := by
  simp only [pairing,Matrix.smul_apply,smul_eq_mul,mul_left_comm _ r,Finset.mul_sum]

theorem pairing_right_sum {α : Type*} (s : Finset α) (W : Matrix (Fin m) (Fin n) ℝ)
    (C : α → Matrix (Fin m) (Fin n) ℝ) :
    pairing W (∑ t ∈ s, C t) = ∑ t ∈ s, pairing W (C t) := by
  classical
  induction s using Finset.induction_on with
  | empty => simp [pairing]
  | @insert a s h ih => rw [sum_insert h,sum_insert h,pairing_right_add,ih]

theorem nuclear_add_le (C D : Matrix (Fin m) (Fin n) ℝ) :
    nuclearNorm (C + D) ≤ nuclearNorm C + nuclearNorm D := by
  obtain ⟨W,hW,_,h⟩ := exists_nuclear_dual (C+D)
  rw [← h,pairing_right_add]
  exact add_le_add (pairing_le_nuclearNorm C hW) (pairing_le_nuclearNorm D hW)

theorem nuclear_sum_le {α : Type*} (s : Finset α) (C : α → Matrix (Fin m) (Fin n) ℝ) :
    nuclearNorm (∑ t ∈ s, C t) ≤ ∑ t ∈ s, nuclearNorm (C t) := by
  obtain ⟨W,hW,_,h⟩ := exists_nuclear_dual (∑ t ∈ s, C t)
  rw [← h,pairing_right_sum]
  exact sum_le_sum fun i _ ↦ pairing_le_nuclearNorm _ hW

theorem nuclear_nonneg (C : Matrix (Fin m) (Fin n) ℝ) : 0 ≤ nuclearNorm C :=
  Finset.sum_nonneg fun _ _ ↦ C.toEuclideanLin.singularValues_nonneg _

theorem nuclear_smul (C : Matrix (Fin m) (Fin n) ℝ) {r : ℝ} (hr : 0 ≤ r) :
    nuclearNorm (r • C) = r * nuclearNorm C := by
  obtain ⟨U,hU,_,hu⟩ := exists_nuclear_dual (r • C)
  obtain ⟨W,hW,_,hw⟩ := exists_nuclear_dual C
  apply le_antisymm
  · rw [← hu,pairing_right_smul]
    exact mul_le_mul_of_nonneg_left (pairing_le_nuclearNorm _ hU) hr
  · rw [← hw,← pairing_right_smul]
    exact pairing_le_nuclearNorm _ hW

theorem nuclear_inAxes (P : Axes m) (C : Matrix (Fin m) (Fin n) ℝ) (Q : Axes n) :
    nuclearNorm (inAxes P C Q) = nuclearNorm C := by
  obtain ⟨W,hW,hWt,hw⟩ := exists_nuclear_dual C
  obtain ⟨U,hU,hUt,hu⟩ := exists_nuclear_dual (inAxes P C Q)
  apply le_antisymm
  · have h := pairing_le_nuclearNorm C (contractions_fromAxes P Q hU hUt).1
    rwa [← pairing_inAxes P _ C Q, inAxes_fromAxes, hu] at h
  · rw [← hw,← pairing_inAxes P W C Q]
    exact pairing_le_nuclearNorm _ (contractions_inAxes P Q hW hWt).1

theorem nuclear_le_entries (C : Matrix (Fin m) (Fin n) ℝ) :
    nuclearNorm C ≤ entrySum C := by
  obtain ⟨W,hW,ht,he⟩ := exists_nuclear_dual C
  rw [← he]
  exact pairing_le_entrySum (rowColumnBounds_of_contractions hW ht) C

theorem nuclear_of_matching {C : Matrix (Fin m) (Fin n) ℝ} (matching : PartialMatching C) :
    nuclearNorm C = entrySum C := by
  apply le_antisymm (nuclear_le_entries C)
  rw [← pairing_signMask C]
  exact pairing_le_nuclearNorm _ (signMask_contractions matching).1

theorem nuclear_diagonal (d : Fin m → ℝ) : nuclearNorm (diagonal d) = ∑ i, |d i| := by
  have h : PartialMatching (diagonal d) := by
    constructor <;> intro i j k hj hk <;>
      simp only [diagonal_apply] at hj hk <;> split at hj <;> split at hk <;> grind
  rw [nuclear_of_matching h]
  simp [entrySum,diagonal_apply,apply_ite abs]

end SharedAxes

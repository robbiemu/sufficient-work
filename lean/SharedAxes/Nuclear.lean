module

public import SharedAxes.PrivateAxes
public import SharedAxes.Dual
public import Mathlib.Analysis.InnerProductSpace.SingularValues

/-! The finite sum of Mathlib singular values has a maximizing dual contraction. -/

@[expose] public section

namespace SharedAxes

open Matrix
open scoped BigOperators

variable {m n : ℕ}

noncomputable def nuclearNorm (C : Matrix (Fin m) (Fin n) ℝ) : ℝ :=
  ∑ i : Fin n, C.toEuclideanLin.singularValues i

/-- In a right singular basis, the column lengths are exactly the
ordered singular values, including zeros. -/
theorem singular_rows (C : Matrix (Fin m) (Fin n) ℝ) :
    ∃ Q : Axes n, (gram (C * Q.val)ᵀ).IsDiag ∧
      ∀ i : Fin n, ‖rowVector (C * Q.val)ᵀ i‖ = C.toEuclideanLin.singularValues i := by
  let F := C.toEuclideanLin
  let h := F.isSymmetric_adjoint_comp_self
  have hn : Module.finrank ℝ (EuclideanSpace ℝ (Fin n)) = n := by simp
  let v := h.eigenvectorBasis hn
  let s (i : Fin n) := F.singularValues i
  let Q := basisAxes v
  let T := (C * Q.val)ᵀ
  have hv (i : Fin n) : rowVector T i = F (v i) := rfl
  have hin (i j : Fin n) : inner ℝ (rowVector T i) (rowVector T j) =
      (s i)^2 * inner ℝ (v i) (v j) := by
    rw [hv, hv, ← LinearMap.adjoint_inner_left]
    have he : F.adjoint (F (v i)) = (s i)^2 • v i := by
      change (F.adjoint ∘ₗ F) (v i) = (F.singularValues i)^2 • v i
      rw [F.sq_singularValues_fin hn i]
      exact h.apply_eigenvectorBasis hn i
    rw [he, real_inner_smul_left]
  have hd : (gram T).IsDiag := by
    intro i j hij
    rw [← row_inner, hin, v.orthonormal.inner_eq_zero hij, mul_zero]
  have hlen (i : Fin n) : ‖rowVector T i‖ = s i := by
    apply (sq_eq_sq₀ (norm_nonneg _) (F.singularValues_nonneg _)).mp
    have he := hin i i
    simpa only [real_inner_self_eq_norm_sq, v.orthonormal.norm_eq_one, one_pow, mul_one] using he
  exact ⟨Q,hd,hlen⟩

/-- Squared Frobenius norm in right singular coordinates. -/
theorem pairing_singular (C : Matrix (Fin m) (Fin n) ℝ) :
    pairing C C = ∑ i : Fin n, (C.toEuclideanLin.singularValues i)^2 := by
  obtain ⟨Q,_,hlen⟩ := singular_rows C
  have hp : pairing (C * Q.val) (C * Q.val) = pairing C C := by
    simpa only [inAxes,OneMemClass.coe_one,transpose_one,Matrix.one_mul] using pairing_inAxes 1 C C Q
  rw [← hp,pairing,Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro i _
  rw [← hlen,← real_inner_self_eq_norm_sq,row_inner]
  rfl

/-- Construct a rectangular singular representative. Each nonzero column in the input
eigenbasis is placed on a distinct output coordinate; zero singular values use no coordinate. -/
theorem singular_matching (C : Matrix (Fin m) (Fin n) ℝ) :
    ∃ (P : Axes m) (Q : Axes n), PartialMatching (inAxes P C Q) ∧
      entrySum (inAxes P C Q) = nuclearNorm C := by
  obtain ⟨Q,hd,hlen⟩ := singular_rows C
  let T := (C * Q.val)ᵀ
  obtain ⟨P, hm, hs⟩ := align_orthogonal_rows T hd
  have ht : (T * P.val)ᵀ = inAxes P C Q := by
    simp only [T, inAxes, transpose_mul, transpose_transpose, Matrix.mul_assoc]
  refine ⟨P, Q, ht ▸ hm.transpose, ?_⟩
  rw [← ht]
  change ∑ i, ∑ j, |(T * P.val) j i| = ∑ j : Fin n, C.toEuclideanLin.singularValues j
  rw [Finset.sum_comm]
  exact Finset.sum_congr rfl fun i _ ↦ (hs i).trans (hlen i)

theorem pairing_le_nuclearNorm (C : Matrix (Fin m) (Fin n) ℝ) {W : Matrix (Fin m) (Fin n) ℝ}
    (hW : Contraction W) : pairing W C ≤ nuclearNorm C := by
  obtain ⟨P, Q, _, hs⟩ := singular_matching C
  obtain ⟨hc, hc'⟩ := contractions_inAxes P Q hW hW.transpose
  rw [← pairing_inAxes P W C Q, ← hs]
  exact pairing_le_entrySum (rowColumnBounds_of_contractions hc hc') _

theorem exists_nuclear_dual (C : Matrix (Fin m) (Fin n) ℝ) :
    ∃ W : Matrix (Fin m) (Fin n) ℝ,
      Contraction W ∧ Contraction Wᵀ ∧ pairing W C = nuclearNorm C := by
  obtain ⟨P, Q, hm, hs⟩ := singular_matching C
  let S := signMask (inAxes P C Q)
  obtain ⟨hc, ht⟩ := signMask_contractions hm
  obtain ⟨hw, hw'⟩ := contractions_fromAxes P Q hc ht
  refine ⟨fromAxes P S Q, hw, hw', ?_⟩
  rw [← pairing_inAxes P _ C Q, inAxes_fromAxes]
  exact (pairing_signMask _).trans hs

/-- The spectral definition equals the attained dual maximum over the whole operator unit ball. -/
theorem nuclearNorm_isGreatest (C : Matrix (Fin m) (Fin n) ℝ) :
    IsGreatest {r | ∃ W, Contraction W ∧ pairing W C = r} (nuclearNorm C) := by
  obtain ⟨W, hw, _, he⟩ := exists_nuclear_dual C
  exact ⟨⟨W, hw, he⟩, fun _ ⟨V, hv, e⟩ ↦ e ▸ pairing_le_nuclearNorm C hv⟩

theorem nuclear_le_entrySum_inAxes (P : Axes m) (C : Matrix (Fin m) (Fin n) ℝ) (Q : Axes n) :
    nuclearNorm C ≤ entrySum (inAxes P C Q) := by
  obtain ⟨W, hw, ht, he⟩ := exists_nuclear_dual C
  obtain ⟨hc, hc'⟩ := contractions_inAxes P Q hw ht
  rw [← he, ← pairing_inAxes P W C Q]
  exact pairing_le_entrySum (rowColumnBounds_of_contractions hc hc') _

/-- Equality of the actual entry sum and singular-value sum is equivalent to matching support. -/
theorem entrySum_eq_nuclear_iff (P : Axes m) (C : Matrix (Fin m) (Fin n) ℝ) (Q : Axes n) :
    entrySum (inAxes P C Q) = nuclearNorm C ↔ PartialMatching (inAxes P C Q) := by
  constructor
  · intro he
    obtain ⟨W, hw, ht, hd⟩ := exists_nuclear_dual C
    obtain ⟨hc, hc'⟩ := contractions_inAxes P Q hw ht
    apply matching_of_pairing_eq (rowColumnBounds_of_contractions hc hc')
    rw [pairing_inAxes, hd, he]
  · intro hm
    let S := signMask (inAxes P C Q)
    obtain ⟨hc, ht⟩ := signMask_contractions hm
    obtain ⟨hw, _⟩ := contractions_fromAxes P Q hc ht
    apply le_antisymm _ (nuclear_le_entrySum_inAxes P C Q)
    have he := pairing_le_nuclearNorm C hw
    rwa [← pairing_inAxes P _ C Q, inAxes_fromAxes, pairing_signMask] at he

end SharedAxes

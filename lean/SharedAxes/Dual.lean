module

public import SharedAxes.Bases
public import Mathlib.LinearAlgebra.Matrix.Trace

/-! Orthogonal changes preserve the dual pairing. The signs on a matching form a contraction. -/

@[expose] public section

namespace SharedAxes

open Matrix
open scoped BigOperators

variable {m n k : ℕ}

/-- Euclidean operator norm at most one, expressed using squared lengths. -/
def Contraction (W : Matrix (Fin m) (Fin n) ℝ) : Prop :=
  ∀ x, (W *ᵥ x) ⬝ᵥ (W *ᵥ x) ≤ x ⬝ᵥ x

theorem contraction_iff_opNorm (W : Matrix (Fin m) (Fin n) ℝ) :
    Contraction W ↔ ‖W.toEuclideanLin.toContinuousLinearMap‖ ≤ 1 := by
  have hsq {s : ℕ} (x : Fin s → ℝ) : ‖WithLp.toLp 2 x‖^2 = x ⬝ᵥ x := by
    simpa only [sq, dotProduct] using EuclideanSpace.real_norm_sq_eq (WithLp.toLp 2 x)
  rw [ContinuousLinearMap.opNorm_le_iff zero_le_one]
  constructor
  · intro h x
    rw [one_mul]
    apply le_of_sq_le_sq _ (norm_nonneg _)
    change ‖WithLp.toLp 2 (W *ᵥ WithLp.ofLp x)‖^2 ≤ ‖WithLp.toLp 2 (WithLp.ofLp x)‖^2
    simpa only [hsq] using h (WithLp.ofLp x)
  · intro h x
    have he := h (WithLp.toLp 2 x)
    rw [one_mul] at he
    change ‖WithLp.toLp 2 (W *ᵥ x)‖ ≤ ‖WithLp.toLp 2 x‖ at he
    simpa only [hsq] using (sq_le_sq₀ (norm_nonneg _) (norm_nonneg _)).mpr he

theorem Contraction.transpose {W : Matrix (Fin m) (Fin n) ℝ} (hw : Contraction W) :
    Contraction Wᵀ := by
  rw [contraction_iff_opNorm] at hw ⊢
  rw [← W.conjTranspose_eq_transpose_of_trivial, W.toEuclideanLin_conjTranspose_eq_adjoint,
    LinearMap.adjoint_toContinuousLinearMap, ContinuousLinearMap.adjoint.norm_map]
  exact hw

private theorem gram_energy (W : Matrix (Fin m) (Fin n) ℝ) (x : Fin n → ℝ) :
    (W *ᵥ x) ⬝ᵥ (W *ᵥ x) = x ⬝ᵥ ((Wᵀ * W) *ᵥ x) := by
  rw [← mulVec_mulVec, dotProduct_transpose_mulVec]

theorem Contraction.comp {W : Matrix (Fin m) (Fin k) ℝ} {U : Matrix (Fin k) (Fin n) ℝ}
    (hW : Contraction W) (hU : Contraction U) : Contraction (W * U) := by
  intro x
  rw [← mulVec_mulVec]
  exact (hW _).trans (hU _)

theorem axes_contraction (P : Axes m) : Contraction P.val ∧ Contraction P.valᵀ := by
  constructor <;> intro x
  · rw [gram_energy, axes_transpose_mul, one_mulVec]
  · rw [gram_energy, transpose_transpose, axes_mul_transpose, one_mulVec]

private theorem column_bound {W : Matrix (Fin m) (Fin n) ℝ} (hW : Contraction W) (j : Fin n) :
    ∑ i, (W i j)^2 ≤ 1 := by
  have h := hW (Pi.single j 1)
  rw [mulVec_single_one, dotProduct_single_one, Pi.single_eq_same] at h
  simpa only [dotProduct, col_apply, sq] using h

theorem Contraction.abs_entry_le_one {W : Matrix (Fin m) (Fin n) ℝ} (hW : Contraction W)
    (i : Fin m) (j : Fin n) : |W i j| ≤ 1 := by
  have hsq := (Finset.single_le_sum (f := fun k ↦ (W k j)^2)
    (fun k _ ↦ sq_nonneg (W k j)) (Finset.mem_univ i)).trans (column_bound hW j)
  rw [← sq_abs] at hsq
  exact le_of_sq_le_sq (by simpa using hsq) zero_le_one

theorem rowColumnBounds_of_contractions {W : Matrix (Fin m) (Fin n) ℝ}
    (hW : Contraction W) (ht : Contraction Wᵀ) : RowColumnBounds W :=
  ⟨column_bound ht, column_bound hW⟩

theorem contractions_inAxes (P : Axes m) (Q : Axes n) {W : Matrix (Fin m) (Fin n) ℝ}
    (hW : Contraction W) (ht : Contraction Wᵀ) :
    Contraction (inAxes P W Q) ∧ Contraction (inAxes P W Q)ᵀ := by
  refine ⟨((axes_contraction P).2.comp hW).comp (axes_contraction Q).1, ?_⟩
  simp only [inAxes, transpose_mul, transpose_transpose]
  exact (axes_contraction Q).2.comp (ht.comp (axes_contraction P).1)

def fromAxes (P : Axes m) (T : Matrix (Fin m) (Fin n) ℝ) (Q : Axes n) :=
  P.val * T * Q.valᵀ

theorem contractions_fromAxes (P : Axes m) (Q : Axes n) {W : Matrix (Fin m) (Fin n) ℝ}
    (hW : Contraction W) (ht : Contraction Wᵀ) :
    Contraction (fromAxes P W Q) ∧ Contraction (fromAxes P W Q)ᵀ := by
  refine ⟨((axes_contraction P).1.comp hW).comp (axes_contraction Q).2, ?_⟩
  simp only [fromAxes, transpose_mul, transpose_transpose]
  exact (axes_contraction Q).1.comp (ht.comp (axes_contraction P).2)

theorem inAxes_fromAxes (P : Axes m) (T : Matrix (Fin m) (Fin n) ℝ) (Q : Axes n) :
    inAxes P (fromAxes P T Q) Q = T := by
  simp only [inAxes, fromAxes, Matrix.mul_assoc, ← Matrix.mul_assoc P.valᵀ P.val,
    axes_transpose_mul, Matrix.one_mul, Matrix.mul_one]

theorem pairing_inAxes (P : Axes m) (W T : Matrix (Fin m) (Fin n) ℝ) (Q : Axes n) :
    pairing (inAxes P W Q) (inAxes P T Q) = pairing W T := by
  change trace (inAxes P W Q * (inAxes P T Q)ᵀ) = trace (W * Tᵀ)
  have he : inAxes P W Q * (inAxes P T Q)ᵀ = P.valᵀ * (W * Tᵀ) * P.val := by
    simp only [inAxes, transpose_mul, transpose_transpose, Matrix.mul_assoc,
      ← Matrix.mul_assoc Q.val Q.valᵀ, axes_mul_transpose, Matrix.one_mul]
  rw [he, trace_mul_cycle, axes_mul_transpose, Matrix.one_mul]

noncomputable def entrySign (x : ℝ) : ℝ := if x = 0 then 0 else if 0 < x then 1 else -1

private theorem entrySign_mul (x : ℝ) : entrySign x * x = |x| := by
  rcases lt_trichotomy x 0 with h | rfl | h
  · simp [entrySign, h.ne, not_lt_of_gt h, abs_of_neg h]
  · simp [entrySign]
  · simp [entrySign, h.ne', h, abs_of_pos h]

private theorem entrySign_sq (x : ℝ) : (entrySign x)^2 ≤ 1 := by
  unfold entrySign
  split_ifs <;> norm_num

noncomputable def signMask (T : Matrix (Fin m) (Fin n) ℝ) : Matrix (Fin m) (Fin n) ℝ :=
  T.map entrySign

theorem pairing_signMask (T : Matrix (Fin m) (Fin n) ℝ) :
    pairing (signMask T) T = entrySum T := by
  simp only [pairing, signMask, map_apply, entrySign_mul, entrySum]

private theorem matching_signMask {T : Matrix (Fin m) (Fin n) ℝ} (h : PartialMatching T) :
    PartialMatching (signMask T) := by
  have he (i : Fin m) (j : Fin n) : signMask T i j ≠ 0 → T i j ≠ 0 := by
    intro hs hz
    exact hs (by simp [signMask, hz, entrySign])
  exact ⟨fun i j k hj hk ↦ h.1 _ _ _ (he i j hj) (he i k hk),
    fun j i k hi hk ↦ h.2 _ _ _ (he i j hi) (he k j hk)⟩

private theorem matching_contraction {W : Matrix (Fin m) (Fin n) ℝ} (h : PartialMatching W)
    (hw : ∀ i j, (W i j)^2 ≤ 1) : Contraction W := by
  let d := diag (Wᵀ * W)
  have hg : diagonal d = Wᵀ * W := by
    exact (by simpa only [transpose_transpose] using h.transpose.gram_isDiag :
      (Wᵀ * W).IsDiag).diagonal_diag
  have hd (j : Fin n) : d j ≤ 1 := by
    change (∑ i, W i j * W i j) ≤ 1
    by_cases hs : ∃ i, W i j ≠ 0
    · obtain ⟨i, hi⟩ := hs
      rw [Finset.sum_eq_single i]
      · simpa only [sq] using hw i j
      · intro k _ hki
        have hz : W k j = 0 := by
          by_contra hk
          exact hki (h.2 j k i hk hi)
        rw [hz, zero_mul]
      · simp
    · have hz : ∀ i, W i j = 0 := by simpa using hs
      simp [hz]
  intro x
  rw [gram_energy, ← hg]
  change ∑ j, x j * (diagonal d *ᵥ x) j ≤ ∑ j, x j * x j
  apply Finset.sum_le_sum
  intro j _
  rw [mulVec_diagonal, mul_left_comm]
  simpa using mul_le_mul_of_nonneg_right (hd j) (mul_self_nonneg (x j))

theorem signMask_contractions {T : Matrix (Fin m) (Fin n) ℝ} (h : PartialMatching T) :
    Contraction (signMask T) ∧ Contraction (signMask T)ᵀ :=
  ⟨matching_contraction (matching_signMask h) (fun i j ↦ entrySign_sq (T i j)),
    matching_contraction (matching_signMask h).transpose (fun j i ↦ entrySign_sq (T i j))⟩

end SharedAxes

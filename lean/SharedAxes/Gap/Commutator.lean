module

public import SharedAxes.Gap.Width
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! The commutator estimate. Move one matrix to the dual side of the trace, then
subtract the spectral midpoint before taking operator norms. -/

@[expose] public section

noncomputable section

namespace SharedAxes.Gap

open Matrix Finset

variable {m n k : ℕ}

theorem pairing_op (W T : Matrix (Fin m) (Fin n) ℝ) :
    pairing W T ≤ op W * nuclearNorm T := by
  by_cases h : op W = 0
  · have hz := (op_zero_iff W).mp h
    rw [h,zero_mul,hz]
    simp [pairing]
  have hp := (op_nn W).lt_of_ne (Ne.symm h)
  have hw : Contraction ((op W)⁻¹ • W) := by
    apply (contraction_iff_opNorm _).mpr
    change op _ ≤ _
    rw [op_smul,abs_of_pos (inv_pos.mpr hp),inv_mul_cancel₀ h]
  have hb := pairing_le_nuclearNorm T hw
  have hh (r : ℝ) : pairing (r • W) T = r * pairing W T := by
    simp only [pairing, Matrix.smul_apply,smul_eq_mul,Finset.mul_sum,mul_assoc]
  rwa [hh, inv_mul_le_iff₀ hp] at hb

theorem nuclear_right (A : Matrix (Fin m) (Fin k) ℝ) (B : Matrix (Fin k) (Fin n) ℝ) :
    nuclearNorm (A * B) ≤ op B * nuclearNorm A := by
  obtain ⟨W,hW,_,h⟩ := exists_nuclear_dual (A * B)
  have he : pairing W (A * B) = pairing (W * Bᵀ) A := by
    change trace (W * (A * B)ᵀ) = trace (W * Bᵀ * Aᵀ)
    rw [transpose_mul,Matrix.mul_assoc]
  rw [← h,he]
  exact (pairing_op _ _).trans
    (mul_le_mul_of_nonneg_right ((op_mul_left Bᵀ hW).trans_eq (op_transpose B)) (nuclear_nonneg A))

theorem nuclear_left (A : Matrix (Fin m) (Fin k) ℝ) (B : Matrix (Fin k) (Fin n) ℝ) :
    nuclearNorm (A * B) ≤ op A * nuclearNorm B := by
  obtain ⟨W,hW,_,h⟩ := exists_nuclear_dual (A * B)
  have he : pairing W (A * B) = pairing (Aᵀ * W) B := by
    change trace (W * (A * B)ᵀ) = trace (Aᵀ * W * Bᵀ)
    rw [transpose_mul,← Matrix.mul_assoc,trace_mul_cycle]
  rw [← h,he]
  exact (pairing_op _ _).trans
    (mul_le_mul_of_nonneg_right ((op_mul_right Aᵀ hW).trans_eq (op_transpose A)) (nuclear_nonneg B))

theorem nuclear_neg (A : Matrix (Fin m) (Fin n) ℝ) : nuclearNorm (-A) = nuclearNorm A := by
  have neg (X : Matrix (Fin m) (Fin n) ℝ) : nuclearNorm (-X) ≤ nuclearNorm X := by
    obtain ⟨W,hW,_,h⟩ := exists_nuclear_dual (-X)
    rw [← h,show pairing W (-X) = pairing (-W) X by simp [pairing]]
    exact pairing_le_nuclearNorm X (by
      intro x
      simpa only [Matrix.neg_mulVec,neg_dotProduct,dotProduct_neg,neg_neg] using hW x)
  exact (neg A).antisymm (by simpa using neg (-A))

def bracket (H K : Matrix (Fin m) (Fin m) ℝ) := H*K - K*H

theorem bracket_bound (M H : Matrix (Fin m) (Fin m) ℝ) (c d : ℝ)
    (h : op (H - c • (1 : Matrix (Fin m) (Fin m) ℝ)) ≤ d/2) :
    nuclearNorm (bracket M H) ≤ d * nuclearNorm M := by
  let T := H - c • (1 : Matrix (Fin m) (Fin m) ℝ)
  have he : bracket M H = M * T + -(T * M) := by
    simp only [bracket,T,Matrix.mul_sub,Matrix.sub_mul,Matrix.mul_smul,Matrix.smul_mul,
      Matrix.one_mul,Matrix.mul_one]
    abel
  rw [he]
  refine (nuclear_add_le _ _).trans ?_
  rw [nuclear_neg]
  refine (add_le_add (nuclear_right _ _) (nuclear_left _ _)).trans ?_
  exact (add_le_add (mul_le_mul_of_nonneg_right h (nuclear_nonneg M))
    (mul_le_mul_of_nonneg_right h (nuclear_nonneg M))).trans_eq (by ring)

private theorem bracket_split (H K : Matrix (Fin m) (Fin m) ℝ) :
    bracket H K = bracket (off H) K + -bracket (off K) (diagonal (diag H)) := by
  have h : diagonal (diag H) * diagonal (diag K) = diagonal (diag K) * diagonal (diag H) := by
    rw [diagonal_mul_diagonal,diagonal_mul_diagonal]
    exact congrArg diagonal (funext fun _ ↦ mul_comm _ _)
  simp only [bracket,off,Matrix.sub_mul,Matrix.mul_sub,h]
  abel

variable [NeZero m]

theorem commutator (C : Matrix (Fin m) (Fin n) ℝ) (D : Matrix (Fin m) (Fin k) ℝ)
    (P : Axes m) :
    nuclearNorm (bracket (gram C) (gram D)) ≤
      width D * nuclearNorm (off (inBasis P (gram C))) +
      width C * nuclearNorm (off (inBasis P (gram D))) := by
  have he : inBasis P (bracket (gram C) (gram D)) = bracket (inBasis P (gram C)) (inBasis P (gram D)) := by
    unfold bracket
    rw [← inBasis_mul,← inBasis_mul]
    simp only [inBasis,Matrix.mul_sub,Matrix.sub_mul]
  rw [← nuclear_inAxes P _ P]
  change nuclearNorm (inBasis P _) ≤ _
  rw [he,bracket_split]
  refine (nuclear_add_le _ _).trans ?_
  rw [nuclear_neg]
  exact add_le_add (bracket_bound _ _ _ _ (centered_rotated P D))
    (bracket_bound _ _ _ _ (centered_diag P C))

end SharedAxes.Gap

module

public import SharedAxes.Gap.Length
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Euclidean operator bounds in the supplied bases. The sides may be rectangular
or have no coordinates. -/

@[expose] public section

noncomputable section

namespace SharedAxes.Gap

open Matrix Finset

variable {m n k : ℕ}

def op (C : Matrix (Fin m) (Fin n) ℝ) := ‖C.toEuclideanLin.toContinuousLinearMap‖

theorem op_nn (C : Matrix (Fin m) (Fin n) ℝ) : 0 ≤ op C := norm_nonneg _

theorem op_transpose (C : Matrix (Fin m) (Fin n) ℝ) : op Cᵀ = op C := by
  unfold op
  rw [← C.conjTranspose_eq_transpose_of_trivial, C.toEuclideanLin_conjTranspose_eq_adjoint,
    LinearMap.adjoint_toContinuousLinearMap, ContinuousLinearMap.adjoint.norm_map]

theorem op_smul (C : Matrix (Fin m) (Fin n) ℝ) (r : ℝ) : op (r • C) = |r| * op C := by
  unfold op
  rw [map_smul]
  change ‖r • C.toEuclideanLin.toContinuousLinearMap‖ = _
  rw [norm_smul,Real.norm_eq_abs]

theorem op_zero_iff (C : Matrix (Fin m) (Fin n) ℝ) : op C = 0 ↔ C = 0 := by
  rw [op,norm_eq_zero]
  change LinearMap.toContinuousLinearMap _ = 0 ↔ _
  rw [map_eq_zero_iff _ (LinearMap.toContinuousLinearMap.injective)]
  exact map_eq_zero_iff _ (Matrix.toEuclideanLin.injective)

theorem op_le {r : ℝ} (hr : 0 ≤ r) (C : Matrix (Fin m) (Fin n) ℝ) :
    op C ≤ r ↔ ∀ x, len (C *ᵥ x) ≤ r * len x := by
  simp only [op,ContinuousLinearMap.opNorm_le_iff hr,len_euclidean]
  exact ⟨fun h x ↦ h (WithLp.toLp 2 x), fun h x ↦ h (WithLp.ofLp x)⟩

theorem op_mulVec (C : Matrix (Fin m) (Fin n) ℝ) (x : Fin n → ℝ) :
    len (C *ᵥ x) ≤ op C * len x := (op_le (op_nn C) C).mp le_rfl x

theorem op_column (C : Matrix (Fin m) (Fin n) ℝ) (j : Fin n) : len (C.col j) ≤ op C := by
  have h := op_mulVec C (Pi.single j 1)
  have hu : len (Pi.single j (1:ℝ)) = 1 := by
    simp [len, energy, Pi.single_apply, ite_pow]
  simpa only [mulVec_single_one,hu,mul_one] using h

theorem op_mul (A : Matrix (Fin m) (Fin k) ℝ) (B : Matrix (Fin k) (Fin n) ℝ) :
    op (A * B) ≤ op A * op B := by
  apply (op_le (mul_nonneg (op_nn A) (op_nn B)) _).mpr
  intro x
  rw [← mulVec_mulVec,mul_assoc]
  exact (op_mulVec _ _).trans (mul_le_mul_of_nonneg_left (op_mulVec _ _) (op_nn _))

theorem op_mul_left {A : Matrix (Fin m) (Fin k) ℝ} (B : Matrix (Fin k) (Fin n) ℝ)
    (h : Contraction A) : op (A * B) ≤ op B :=
  (op_mul _ _).trans <| mul_le_of_le_one_left (op_nn B) ((contraction_iff_opNorm A).mp h)

theorem op_mul_right (A : Matrix (Fin m) (Fin k) ℝ) {B : Matrix (Fin k) (Fin n) ℝ}
    (h : Contraction B) : op (A * B) ≤ op A :=
  (op_mul _ _).trans <| mul_le_of_le_one_right (op_nn A) ((contraction_iff_opNorm B).mp h)

theorem op_inAxes (P : Axes m) (C : Matrix (Fin m) (Fin n) ℝ) (Q : Axes n) :
    op (inAxes P C Q) = op C := by
  apply le_antisymm
  · exact (op_mul_right _ (axes_contraction Q).1).trans (op_mul_left _ (axes_contraction P).2)
  · have h : fromAxes P (inAxes P C Q) Q = C := by
      simp only [fromAxes,inAxes, Matrix.mul_assoc, ← Matrix.mul_assoc P.val P.valᵀ,
        axes_mul_transpose,Matrix.one_mul,Matrix.mul_one]
    exact (congrArg op h.symm).trans_le (show op (fromAxes P (inAxes P C Q) Q) ≤ op (inAxes P C Q) from
      (op_mul_right _ (axes_contraction Q).2).trans (op_mul_left _ (axes_contraction P).1))

end SharedAxes.Gap

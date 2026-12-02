module

public import FixedGridQuantization.Ternary
public import Mathlib.LinearAlgebra.UnitaryGroup
public import Mathlib.LinearAlgebra.Matrix.Trace
public import Mathlib.LinearAlgebra.Matrix.Notation
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith

/-! Orthogonal changes of both outer axes and their two Frobenius invariants. -/

@[expose] public section

namespace GaugeFloors

open Matrix FixedGridQuantization

abbrev M₂ := Matrix (Fin 2) (Fin 2) ℝ
abbrev O₂ := Matrix.orthogonalGroup (Fin 2) ℝ

/-- The allowed action in the deterministic outer-rotation model. -/
def OuterOrbit (K T : M₂) : Prop :=
  ∃ L R : O₂, T = (L : M₂) * K * (R : M₂)ᵀ

theorem ortho_mul_transpose (U : O₂) : (U : M₂) * (U : M₂)ᵀ = 1 :=
  (Matrix.mem_orthogonalGroup_iff (Fin 2) ℝ).mp U.property

theorem ortho_transpose_mul (U : O₂) : (U : M₂)ᵀ * (U : M₂) = 1 :=
  (Matrix.mem_orthogonalGroup_iff' (Fin 2) ℝ).mp U.property

theorem transpose_orthogonal (U : O₂) : (U : M₂)ᵀ ∈ O₂ :=
  (Matrix.mem_orthogonalGroup_iff (Fin 2) ℝ).mpr (by simpa only [transpose_transpose] using ortho_transpose_mul U)

@[refl] theorem OuterOrbit.refl (K : M₂) : OuterOrbit K K :=
  ⟨1, 1, by simp⟩

@[symm] theorem OuterOrbit.symm {K T : M₂} (h : OuterOrbit K T) : OuterOrbit T K := by
  obtain ⟨L, R, rfl⟩ := h
  refine ⟨⟨_, transpose_orthogonal L⟩, ⟨_, transpose_orthogonal R⟩, ?_⟩
  change K = (L : M₂)ᵀ * ((L : M₂) * K * (R : M₂)ᵀ) * ((R : M₂)ᵀ)ᵀ
  simp only [transpose_transpose, Matrix.mul_assoc, ortho_transpose_mul, Matrix.mul_one]
  rw [← Matrix.mul_assoc, ortho_transpose_mul, Matrix.one_mul]

@[trans] theorem OuterOrbit.trans {K T S : M₂} (h : OuterOrbit K T) (g : OuterOrbit T S) :
    OuterOrbit K S := by
  obtain ⟨L, R, rfl⟩ := h
  obtain ⟨U, V, rfl⟩ := g
  exact ⟨U * L, V * R, by simp [Matrix.transpose_mul, Matrix.mul_assoc]⟩

/-- Squared Frobenius norm, expressed invariantly for the orbit calculation. -/
noncomputable def energy (M : M₂) : ℝ := (Mᵀ * M).trace

theorem energy_entries (M : M₂) :
    energy M = M 0 0 ^ 2 + M 0 1 ^ 2 + M 1 0 ^ 2 + M 1 1 ^ 2 := by
  simp [energy, trace, Matrix.mul_apply, Fin.sum_univ_two]
  ring

theorem loss_eq_energy (K Z : M₂) : matrixLoss K Z = energy (K - Z) := by
  simp [energy_entries, matrixLoss, Fin.sum_univ_two]
  ring

theorem energy_rotate (L R : O₂) (K : M₂) :
    energy ((L : M₂) * K * (R : M₂)ᵀ) = energy K := by
  unfold energy
  simp only [transpose_mul, transpose_transpose, Matrix.mul_assoc]
  rw [← Matrix.mul_assoc (L : M₂)ᵀ, ortho_transpose_mul, Matrix.one_mul]
  rw [Matrix.trace_mul_comm, Matrix.mul_assoc, Matrix.mul_assoc,
    ortho_transpose_mul, Matrix.mul_one]

theorem loss_rotate (L R : O₂) (K Z : M₂) :
    matrixLoss ((L : M₂) * K * (R : M₂)ᵀ) ((L : M₂) * Z * (R : M₂)ᵀ) =
      matrixLoss K Z := by
  rw [loss_eq_energy, loss_eq_energy, ← Matrix.sub_mul, ← Matrix.mul_sub, energy_rotate]

theorem abs_det_orthogonal (U : O₂) : |(U : M₂).det| = 1 := by
  have h := congrArg Matrix.det (ortho_mul_transpose U)
  rw [Matrix.det_mul, Matrix.det_transpose, Matrix.det_one] at h
  have hsq : (U : M₂).det ^ 2 = (1 : ℝ) ^ 2 := by simpa only [sq, one_mul] using h
  simpa using (sq_eq_sq_iff_abs_eq_abs _ _).mp hsq

theorem abs_det_rotate (L R : O₂) (K : M₂) :
    |((L : M₂) * K * (R : M₂)ᵀ).det| = |K.det| := by
  simp only [Matrix.det_mul, abs_mul, Matrix.det_transpose, abs_det_orthogonal, one_mul, mul_one]

end GaugeFloors

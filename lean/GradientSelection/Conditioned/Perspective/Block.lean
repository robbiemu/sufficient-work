module

public import GradientSelection.Conditioned.Relaxation
public import Mathlib.LinearAlgebra.Matrix.Notation
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! The two-by-two positive semidefinite constraint in the cosine perspective. -/

@[expose] public section

namespace GradientSelection.Conditioned

open Matrix

private theorem block_quadratic (A B u : ℝ) (x : Fin 2 → ℝ) :
    star x ⬝ᵥ (!![A,u;u,B] *ᵥ x) =
      A*(x 0)^2 + 2*u*x 0*x 1 + B*(x 1)^2 := by
  simp [dotProduct, Matrix.mulVec, Fin.sum_univ_two]
  ring

/-- Given a positive first diagonal, the positive semidefinite constraint is
exactly the geometric-mean bound on the squared off-diagonal entry. -/
theorem perspective_block_iff {A B u : ℝ} (hA : 0 < A) :
    (!![A,u;u,B] : Matrix (Fin 2) (Fin 2) ℝ).PosSemidef ↔ u^2 ≤ A*B := by
  rw [Matrix.posSemidef_iff_dotProduct_mulVec]
  constructor
  · rintro ⟨_,h⟩
    have hn := h ![-(u/A),1]
    rw [block_quadratic] at hn
    have he : A*(-(u/A))^2+2*u*(-(u/A))*1+B*1^2 = (A*B-u^2)/A := by
      field_simp [hA.ne']
      ring
    have h' : 0 ≤ (A*B-u^2)/A := by
      change 0 ≤ A*(-(u/A))^2+2*u*(-(u/A))*1+B*1^2 at hn
      exact he ▸ hn
    exact sub_nonneg.mp (by simpa using (le_div_iff₀ hA).mp h')
  · intro h
    constructor
    · ext i j
      fin_cases i <;> fin_cases j <;> rfl
    · intro x
      rw [block_quadratic]
      have hB : 0 ≤ B-u^2/A := sub_nonneg.mpr ((div_le_iff₀ hA).2 (by simpa [mul_comm] using h))
      have he : A*(x 0)^2+2*u*x 0*x 1+B*(x 1)^2 =
          A*(x 0+(u/A)*x 1)^2+(B-u^2/A)*(x 1)^2 := by
        field_simp [hA.ne']
        ring
      rw [he]
      positivity

end GradientSelection.Conditioned

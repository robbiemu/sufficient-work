module

public import FixedGridQuantization.Coupled.BoxBounds
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-! Explicit factorizations for both choices of the dropped diagonal. -/

@[expose] public section

namespace FixedGridQuantization.Coupled

/-- The chart is multiplied in the original external coordinates. -/
theorem lowerDiagonal_chart {a b c d : ℝ} (h : Box a b c d) :
    Attainable (!![a, b; c, d] : Mat₂) !![2, 1; 1, 1] := by
  let X : Mat₂ := !![1, 1; 3/2, 0]
  let Y : Mat₂ := !![2*c/3, 2*d/3; a-2*c/3, b-2*d/3]
  refine ⟨X, Y, ?_, ?_⟩
  · dsimp only [X, Y]
    rw [mul_two]
    ext i j
    fin_cases i <;> fin_cases j <;> simp
  · have hy₀ := (ternary_eq_one_iff (2*c/3)).2 (by linarith [h.c_lo])
    have hy₁ := (ternary_eq_one_iff (2*d/3)).2 (by linarith [h.d_lo])
    have hy₂ := (ternary_eq_one_iff (a-2*c/3)).2 (by linarith [h.a_lo, h.c_hi])
    have hy₃ := (ternary_eq_zero_iff (b-2*d/3)).2
      ⟨by linarith [h.b_lo, h.d_hi], by linarith [h.b_hi, h.d_lo]⟩
    dsimp only [X, Y]
    rw [round_two, round_two, hy₀, hy₁, hy₂, hy₃, mul_two]
    norm_num [ternary]

/-- Reversing both external coordinates gives the second chart. -/
theorem upperDiagonal_chart {a b c d : ℝ} (h : Box a b c d) :
    Attainable (!![a, b; c, d] : Mat₂) !![1, 1; 1, 2] := by
  let X : Mat₂ := !![3/2, 0; 1, 1]
  let Y : Mat₂ := !![2*a/3, 2*b/3; c-2*a/3, d-2*b/3]
  refine ⟨X, Y, ?_, ?_⟩
  · dsimp only [X, Y]
    rw [mul_two]
    ext i j
    fin_cases i <;> fin_cases j <;> simp
  · have hy₀ := (ternary_eq_one_iff (2*a/3)).2 (by linarith [h.a_lo])
    have hy₁ := (ternary_eq_one_iff (2*b/3)).2 (by linarith [h.b_lo])
    have hy₂ := (ternary_eq_zero_iff (c-2*a/3)).2
      ⟨by linarith [h.c_lo, h.a_hi], by linarith [h.c_hi, h.a_lo]⟩
    have hy₃ := (ternary_eq_one_iff (d-2*b/3)).2 (by linarith [h.d_lo, h.b_hi])
    dsimp only [X, Y]
    rw [round_two, round_two, hy₀, hy₁, hy₂, hy₃, mul_two]
    norm_num [ternary]

theorem box_chart_loss {a b c d : ℝ} (h : Box a b c d) :
    boxOtherLoss a b c d ∈ attainableLosses (!![a, b; c, d] : Mat₂) := by
  rcases le_total d a with hd | ha
  · refine ⟨_, lowerDiagonal_chart h, ?_⟩
    rw [loss_two, boxOtherLoss, fullLoss, min_eq_right hd]
    ring
  · refine ⟨_, upperDiagonal_chart h, ?_⟩
    rw [loss_two, boxOtherLoss, fullLoss, min_eq_left ha]
    ring

end FixedGridQuantization.Coupled

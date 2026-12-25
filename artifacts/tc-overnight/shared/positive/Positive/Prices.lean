module

public import Positive.LeastSquares

@[expose] public section

open Std Lean.Grind

namespace Positive

variable {R : Type} [Field R] [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R]

open Draw

private theorem on_line (w : Vec R) :
    2 ≤ distSq ((Mat.mk (first l₁) (first l₂)).mul w) low := by
  have := OrderedRing.sq_nonneg (a := w.x+2*w.y-3)
  dsimp [first, low, distSq, Mat.mul]
  grind

theorem pure_price (Q : Mat R) :
    Price ⟨first l₁, first l₂⟩ Q low low high high 4 := by
  intro w i j m n
  have := on_line (w i)
  have := on_line (w j)
  have := distSq_nonnegative (Q.mul (w m)) high
  have := distSq_nonnegative (Q.mul (w n)) high
  grind

/-- Lower bounds at the joint threshold. Each row of four certificates
    is in the order low-low, low-high, high-low, high-high. -/
theorem mixed₁ :
    Price ⟨first l₁, first h₁⟩ ⟨first l₂, first h₂⟩ low high low high ((1565 : R)/1813) := by
  refine mixed (400/59) (225/59) (1225/59) (900/59)
    (least_squares ⟨158/177,22/177⟩ ?_ ?_ ?_) (least_squares ⟨89/177,46/177⟩ ?_ ?_ ?_)
    (least_squares ⟨102/59,3/59⟩ ?_ ?_ ?_) (least_squares ⟨79/59,11/59⟩ ?_ ?_ ?_)
    (by grind) (by grind) (by grind)
  all_goals dsimp [first, low, high, Mat.mul, dotError, distSq] <;> grind

theorem mixed₂ :
    Price ⟨first l₁, first h₁⟩ ⟨first h₂, first l₂⟩ low high high low ((1565 : R)/1813) := by
  apply Price.swap
  refine mixed (32/73) (81/146) (121/146) (72/73)
    (least_squares ⟨2/15,574/1095⟩ ?_ ?_ ?_) (least_squares ⟨7/30,1109/2190⟩ ?_ ?_ ?_)
    (least_squares ⟨1/10,587/730⟩ ?_ ?_ ?_) (least_squares ⟨1/5,287/365⟩ ?_ ?_ ?_)
    (by grind) (by grind) (by grind)
  all_goals dsimp [first, low, high, Mat.mul, dotError, distSq] <;> grind

theorem mixed₃ :
    Price ⟨first l₁, first h₂⟩ ⟨first l₂, first h₁⟩ low high low high ((1565 : R)/1813) := by
  refine mixed (560/339) (529/113) (377/339) (420/113)
    (least_squares ⟨1078/1017,142/1017⟩ ?_ ?_ ?_) (least_squares ⟨644/339,32/339⟩ ?_ ?_ ?_)
    (least_squares ⟨763/1017,259/1017⟩ ?_ ?_ ?_) (least_squares ⟨539/339,71/339⟩ ?_ ?_ ?_)
    (by grind) (by grind) (by grind)
  all_goals dsimp [first, low, high, Mat.mul, dotError, distSq] <;> grind

theorem mixed₄ :
    Price ⟨first l₁, first h₂⟩ ⟨first h₁, first l₂⟩ low high high low ((1565 : R)/1813) := by
  apply Price.swap
  refine mixed (500/1813) (845/1813) (720/1813) (1125/1813)
    (least_squares ⟨2696/5439,902/5439⟩ ?_ ?_ ?_) (least_squares ⟨1410/1813,270/1813⟩ ?_ ?_ ?_)
    (least_squares ⟨2510/5439,1445/5439⟩ ?_ ?_ ?_) (least_squares ⟨1348/1813,451/1813⟩ ?_ ?_ ?_)
    (by grind) (by grind) (by grind)
  all_goals dsimp [first, low, high, Mat.mul, dotError, distSq] <;> grind

end Positive
